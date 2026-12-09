"""Per-sector `ql run --flatten-method gp-joint --ttv-search` on young Perren2023 members.

Each run is one star and one 2-minute SPOC sector, searched blind. The queue is
in priority order:

    1  hosts of known young transit signals (``inventory_young.csv``)
    2  pilot leads with SDE >= 9 (``pilot_results.csv``)
    3  other members below 100 Myr with 2-minute data, brightest first

At most 4 `ql run` processes at once (AGENTS.md: 4 concurrent requests per
service). A rate-limit reply stops new runs. Runs are resumable: a star-sector
with a saved ``*_tls.h5`` or a logged failure is not repeated.

    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.sector_gp run --max-tmag 10
    .venv/bin/python -m ttvsurvey.sector_gp collect
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from ttvsurvey.config import RESULTS_DIR, ROOT
from ttvsurvey.downloads import MAX_REQUESTS

LOG = logging.getLogger(__name__)
QL = ROOT / ".venv-pilot" / "bin" / "ql"
RUNS = ROOT / "runs" / "sector_gp"
OUT = RESULTS_DIR / "sector_gp"
STATUS = RUNS / "status.jsonl"
CORES_PER_JOB = 7
TIMEOUT_S = 900  # normal runs take 1-3 min; saturated stars can stall gp-joint
SATURATED_TMAG = 6.0  # run last: slow and rarely useful for timing
SDE_LEAD = 9.0
QL_OPTIONS = (
    "--exptime", "120", "--pipeline", "SPOC",
    "--flatten-method", "gp-joint", "--edge-cutoff", "0.25",
    "--period-limits", "0.5", "12",  # >= 3 transits must fit in one sector
    "--ttv-search", "--ttv-window", "2",
    "--save",
)
H5_FIELDS = (
    "period", "T0", "duration", "SDE", "depth_ppt", "Prot_ls", "odd_even_mismatch",
    "ttv_detected", "ttv_detected_raw", "ttv_pvalue", "ttv_pvalue_robust", "ttv_amplitude",
    "ttv_rms", "ttv_beta", "n_ttv_transits", "ttv_snr_median", "ttv_period_match",
    "ttv_rotation_alias", "ttv_low_snr", "ttv_n_cycle_solutions", "ttv_local_visit_pvalue",
)
# Written by Quicklook from jpdeleon/quicklook#106 on; NaN for older products.
NULL_FIELDS = (
    "ttv_spot_crossing", "ttv_oc_slope_rho", "ttv_oc_slope_p", "ttv_oc_rotation_p",
    "ttv_null_ran", "ttv_null_statistic", "ttv_null_fap", "ttv_null_n_injections",
    "ttv_null_injection_reaches", "ttv_null_control_fires", "ttv_null_control_statistics",
)


def _expand(stars: pd.DataFrame, tier: int) -> pd.DataFrame:
    """One row per star and sector, latest sector first."""
    rows = stars.assign(sector=stars.sectors.astype(str).str.split(",")).explode("sector")
    rows = rows.assign(sector=rows.sector.astype(int), tier=tier)
    return rows.sort_values(["tmag", "tic_id", "sector"], ascending=[True, True, False])


def build_queue(
    targets: pd.DataFrame, young: pd.DataFrame, known: pd.DataFrame, pilot: pd.DataFrame,
    max_tmag: float,
) -> pd.DataFrame:
    """Star-sectors in priority order; a star appears in its highest tier only.

    ``targets``: tic_id, sector, tmag from the 2-minute target lists.
    ``young``: members below 100 Myr matched to TIC (``pilot.select``).
    """
    per_star = targets.groupby("tic_id").agg(
        tmag=("tmag", "first"),
        sectors=("sector", lambda s: ",".join(map(str, sorted(set(s))))),
    ).reset_index()
    info = young[["tic_id", "cluster", "probability", "age_myr"]].drop_duplicates("tic_id")
    known_info = known[["tic_id", "cluster", "probability", "age_myr"]].drop_duplicates("tic_id")
    tier1 = per_star[per_star.tic_id.isin(known.tic_id)].merge(known_info, on="tic_id")
    leads = pilot[pilot.sde >= SDE_LEAD].tic_id
    tier2 = per_star[per_star.tic_id.isin(leads) & ~per_star.tic_id.isin(tier1.tic_id)]
    tier2 = tier2.merge(info, on="tic_id", how="left")
    taken = set(tier1.tic_id) | set(tier2.tic_id)
    tier3 = per_star[per_star.tic_id.isin(info.tic_id) & ~per_star.tic_id.isin(taken)]
    tier3 = tier3[tier3.tmag < max_tmag].merge(info, on="tic_id")
    tier3 = _expand(tier3, 3)
    tier3 = pd.concat([tier3[tier3.tmag >= SATURATED_TMAG], tier3[tier3.tmag < SATURATED_TMAG]])
    queue = pd.concat([_expand(tier1, 1), _expand(tier2, 2), tier3])
    return queue.drop(columns="sectors").reset_index(drop=True)


def command(tic: str, sector: int, folder: Path, ql: Path = QL) -> list[str]:
    return [
        str(ql), "run", "--name", f"TIC{tic}", "--sector", str(sector),
        *QL_OPTIONS, "--outdir", str(folder), "--cores", str(CORES_PER_JOB),
    ]


def folder_for(tic: str, sector: int, runs: Path = RUNS) -> Path:
    return runs / f"TIC{tic}" / f"s{int(sector):03d}"


MAST_TIMEOUT = "Timeout limit of"  # astroquery's message when a MAST query stalls
RETRYABLE = ("rate_limited", "skipped_after_rate_limit", "mast_timeout")
BACKOFF_START_S, BACKOFF_MAX_S = 60, 900


def backoff_seconds(consecutive_timeouts: int) -> int:
    """Pause before the next run after this many MAST timeouts in a row."""
    if consecutive_timeouts <= 0:
        return 0
    return min(BACKOFF_START_S * 2 ** (consecutive_timeouts - 1), BACKOFF_MAX_S)


def classify(returncode: int, log: str, saved: list) -> str:
    if "429" in log and "Too Many Requests" in log:
        return "rate_limited"
    if not saved and MAST_TIMEOUT in log:
        return "mast_timeout"
    if saved:
        return "ok"
    if "No TESS" in log or "not found" in log.lower() or "no data" in log.lower():
        return "no_data"
    return "failed" if returncode else "no_product"


def run_one(row: dict, runs: Path = RUNS, runner=subprocess.run, build=command,
            timeout: int = TIMEOUT_S) -> dict:
    """One `ql run` on one star-sector; never raises."""
    tic, sector = str(row["tic_id"]), int(row["sector"])
    folder = folder_for(tic, sector, runs)
    folder.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    result = {"tic_id": tic, "sector": sector, "tier": int(row["tier"])}
    try:
        done = runner(
            build(tic, sector, folder), capture_output=True, text=True, timeout=timeout,
            env={**os.environ, "MPLBACKEND": "Agg"},
        )
        log = done.stdout + done.stderr
        (folder / "ql.log").write_text(log)
        result["status"] = classify(done.returncode, log, sorted(folder.glob("*_tls.h5")))
    except subprocess.TimeoutExpired:
        result["status"] = "timeout"
    except (OSError, subprocess.SubprocessError) as error:
        LOG.warning("TIC %s s%d: %s", tic, sector, error)
        result["status"] = f"failed: {type(error).__name__}"
    result["seconds"] = round(time.monotonic() - start, 1)
    return result


def done_keys(status: Path = STATUS, retry: tuple = ()) -> set:
    """Star-sectors already finished.

    Rate-limited and MAST-timeout runs are retried; so are older ``no_data``
    records whose log shows a MAST timeout (logged before that status existed).
    Run timeouts are not retried. The latest record for a star-sector wins.
    """
    if not status.exists():
        return set()
    latest = {}
    for line in status.read_text().splitlines():
        rec = json.loads(line)
        latest[(str(rec["tic_id"]), int(rec["sector"]))] = rec["status"]
    return {key for key, state in latest.items()
            if state not in (*RETRYABLE, *retry) and not _hidden_timeout(state, key, status.parent)}


def _hidden_timeout(state: str, key: tuple, runs: Path) -> bool:
    if state != "no_data":
        return False
    log = folder_for(*key, runs) / "ql.log"
    return log.exists() and MAST_TIMEOUT in log.read_text(errors="ignore")


def run_queue(queue: pd.DataFrame, runs: Path = RUNS, runner=subprocess.run,
              jobs: int = MAX_REQUESTS, retry: tuple = (), build=command,
              timeout: int = TIMEOUT_S) -> int:
    status = runs / "status.jsonl"
    runs.mkdir(parents=True, exist_ok=True)
    finished = done_keys(status, retry)
    todo = [r for r in queue.to_dict("records")
            if (str(r["tic_id"]), int(r["sector"])) not in finished]
    LOG.info("%d star-sectors queued, %d already done", len(todo), len(queue) - len(todo))
    limited, lock = threading.Event(), threading.Lock()
    streak = [0]  # consecutive MAST timeouts across workers

    def one(row: dict) -> None:
        if limited.is_set():
            return
        pause = backoff_seconds(streak[0])
        if pause:
            LOG.info("MAST slow (%d timeouts in a row): waiting %d s", streak[0], pause)
            time.sleep(pause)
        result = run_one(row, runs, runner, build, timeout)
        if result["status"] == "rate_limited":
            limited.set()
        with lock, status.open("a") as handle:
            streak[0] = streak[0] + 1 if result["status"] == "mast_timeout" else 0
            handle.write(json.dumps(result) + "\n")
        LOG.info("tier %d TIC %s s%d %s %.0f s", result["tier"], result["tic_id"],
                 result["sector"], result["status"], result["seconds"])

    with ThreadPoolExecutor(max_workers=min(jobs, MAX_REQUESTS)) as pool:
        list(pool.map(one, todo))
    return len(todo)


def read_h5(path: Path) -> dict:
    from quicklook import h5io

    data = h5io.load(str(path))
    out = {"tic_id": str(data.get("ticid", "")), "sector": int(data.get("sector", -1)),
           "path": str(path)}
    for key in (*H5_FIELDS, *NULL_FIELDS):
        out[key] = _cell(data.get(key, np.nan))
    return out


def _cell(value):
    """One CSV cell: numpy scalars unwrapped, arrays joined with ``;``."""
    if isinstance(value, (list, tuple, np.ndarray)) and np.ndim(value) == 1:
        return ";".join(f"{v:.6g}" for v in value)
    return value.item() if hasattr(value, "item") else value


def collect(runs: Path = RUNS, queue_path: Path = OUT / "queue.csv") -> pd.DataFrame:
    """One row per saved search, joined to the queue's tier and membership."""
    rows = [read_h5(p) for p in sorted(runs.glob("TIC*/s*/*_tls.h5"))]
    table = pd.DataFrame(rows)
    if table.empty:
        return table
    table["tic_id"] = [p.split("/TIC")[1].split("/")[0] for p in table.path]
    if queue_path.exists():
        queue = pd.read_csv(queue_path, dtype={"tic_id": str})
        info = queue.drop_duplicates("tic_id")[["tic_id", "tier", "tmag", "cluster",
                                               "probability", "age_myr"]]
        table = table.merge(info, on="tic_id", how="left")
    return table.sort_values(["tier", "tic_id", "sector"]).reset_index(drop=True)


def _load_inputs(max_tmag: float) -> pd.DataFrame:
    from ttvsurvey import pilot

    targets = pilot.spoc_targets()
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    young = pilot.select(targets, members, set(), set())
    known = pd.read_csv(RESULTS_DIR / "inventory_young.csv", dtype={"tic_id": str})
    pilot_runs = pd.read_csv(RESULTS_DIR / "pilot_results.csv", dtype={"tic_id": str})
    return build_queue(targets, young, known, pilot_runs, max_tmag)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("queue", "run", "collect"))
    parser.add_argument("--max-tmag", type=float, default=10.0, help="tier 3 magnitude limit")
    parser.add_argument("--tiers", default="1,2,3")
    parser.add_argument("--retry-failed", action="store_true",
                        help="rerun star-sectors logged as failed (service errors)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    OUT.mkdir(parents=True, exist_ok=True)
    if args.action in ("queue", "run"):
        queue = _load_inputs(args.max_tmag)
        queue.to_csv(OUT / "queue.csv", index=False)
        LOG.info("queue: %s", queue.tier.value_counts().sort_index().to_dict())
        if args.action == "run":
            tiers = {int(t) for t in args.tiers.split(",")}
            retry = ("failed",) if args.retry_failed else ()
            run_queue(queue[queue.tier.isin(tiers)], retry=retry)
    else:
        table = collect()
        table.to_csv(OUT / "runs.csv", index=False)
        LOG.info("%d searches collected", len(table))


if __name__ == "__main__":
    main()
