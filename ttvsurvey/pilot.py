"""Step 5 pilot: blind `ql run` searches of young members with 2-minute SPOC data.

At most 4 `ql run` processes (AGENTS.md: 4 concurrent requests per service),
each with 7 TLS cores. No new star is started after a rate-limit reply.
Quicklook comes from ``QL`` (a separate environment holding the latest commit).
Writes ``pilot_sample.csv``, ``pilot_results.csv`` and ``pilot_summary.json``.
"""

from __future__ import annotations

import io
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
import requests
from quicklook import h5io

from ttvsurvey.config import GALLERY_DIR, RESULTS_DIR, ROOT, SETTINGS, USER_AGENT
from ttvsurvey.crossmatch import match_positions
from ttvsurvey.downloads import MAX_REQUESTS, with_backoff

LOG = logging.getLogger(__name__)
QL = ROOT / ".venv-pilot" / "bin" / "ql"
LIST_URL = "https://tess.mit.edu/public/target_lists/2m/all_targets_S{sector:03d}_v1.csv"
LISTS = ROOT / "cache" / "target_lists"
LIGHTKURVE_CACHE = Path.home() / ".lightkurve" / "cache" / "mastDownload"
STARS = ROOT / "runs" / "pilot" / "stars"
SECTORS = range(1, 108)
MAX_SECTORS = 6
CORES_PER_JOB = 7
TIMEOUT_S = 3600
SDE_LEAD = 9.0
TIC_EPOCH = 2000.0


def _target_list(sector: int, cache: Path) -> pd.DataFrame | None:
    """One sector's 2-minute target list; None when it is not published."""
    path = cache / f"S{sector:03d}.csv"
    if not path.exists():

        def get():
            reply = requests.get(
                LIST_URL.format(sector=sector), headers={"User-Agent": USER_AGENT}, timeout=90
            )
            if reply.status_code != 404:
                reply.raise_for_status()
            return reply

        reply = with_backoff(get)
        if reply.status_code == 404:
            return None
        cache.mkdir(parents=True, exist_ok=True)
        path.write_bytes(reply.content)
    table = pd.read_csv(io.StringIO(path.read_text()), comment="#", dtype={"TICID": str})
    return pd.DataFrame(
        {"tic_id": table.TICID, "ra": table.RA, "dec": table.Dec, "tmag": table.Tmag,
         "sector": sector}
    )


def spoc_targets(sectors=SECTORS, cache: Path = LISTS) -> pd.DataFrame:
    with ThreadPoolExecutor(max_workers=MAX_REQUESTS) as pool:
        tables = list(pool.map(lambda s: _target_list(s, cache), sectors))
    return pd.concat([t for t in tables if t is not None], ignore_index=True)


def select(
    targets: pd.DataFrame, members: pd.DataFrame, searched_gaia: set, known_tics: set,
    *, age_max_myr: float = SETTINGS.young_age_myr,
) -> pd.DataFrame:
    """Crossmatch eligible members below the age ceiling to 2-minute targets."""
    young = members[members.age_myr < age_max_myr].sort_values(
        "probability", ascending=False
    )
    young = young.drop_duplicates("gaia_dr3_id")
    per_star = targets.groupby("tic_id").agg(
        ra=("ra", "first"),
        dec=("dec", "first"),
        tmag=("tmag", "first"),
        sectors=("sector", lambda s: ",".join(map(str, sorted(set(s))))),
    )
    stars = per_star.reset_index().assign(star=lambda d: d.tic_id, epoch=TIC_EPOCH, pmra=0.0,
                                          pmdec=0.0)
    # TIC positions are J2000, so members are propagated back before matching.
    matched = match_positions(stars[["star", "ra", "dec", "epoch", "pmra", "pmdec"]], young)
    matched = matched.sort_values("sep_arcsec").drop_duplicates("gaia_dr3_id")
    out = matched.rename(columns={"star": "tic_id"}).merge(
        per_star[["tmag", "sectors"]], left_on="tic_id", right_index=True
    )
    out = out.merge(young[["gaia_dr3_id", "cluster", "probability", "age_myr"]], on="gaia_dr3_id")
    keep = ~out.gaia_dr3_id.isin(searched_gaia) & ~out.tic_id.isin(known_tics)
    return out[keep].sort_values("tic_id").reset_index(drop=True)


def sample(table: pd.DataFrame, n: int, seed: int = SETTINGS.seed) -> pd.DataFrame:
    order = np.random.default_rng(seed).permutation(len(table))[:n]
    return table.iloc[np.sort(order)].reset_index(drop=True)


def _bytes(paths) -> int:
    return sum(p.stat().st_size for p in paths if p.is_file())


def _downloaded(tic: str) -> int:
    return _bytes(LIGHTKURVE_CACHE.glob(f"TESS/*-{int(tic):016d}-*/*"))


def run_star(row: dict, out: Path, runner=subprocess.run) -> dict:
    """One blind `ql run` on the star's latest sectors; never raises."""
    tic = str(row["tic_id"])
    sectors = str(row["sectors"]).split(",")[-MAX_SECTORS:]
    folder = out / f"TIC{tic}"
    folder.mkdir(parents=True, exist_ok=True)
    command = [
        str(QL), "run", "--name", f"TIC{tic}",
        "--sectors" if len(sectors) > 1 else "--sector", ",".join(sectors),
        "--exptime", "120", "--ttv-search", "--save", "--outdir", str(folder),
        "--cores", str(CORES_PER_JOB),
    ]
    before = _downloaded(tic)
    start = time.monotonic()
    result = {"tic_id": tic, "n_sectors": len(sectors)}
    try:
        done = runner(
            command, capture_output=True, text=True, timeout=TIMEOUT_S,
            env={**os.environ, "MPLBACKEND": "Agg"},
        )
        log = done.stdout + done.stderr
        (folder / "ql.log").write_text(log)
        saved = sorted(folder.glob("*_tls.h5"))
        if "429" in log and "Too Many Requests" in log:
            result["status"] = "rate_limited"
        elif done.returncode or not saved:
            result["status"] = "failed"
        else:
            data = h5io.load(str(saved[-1]))
            result.update(
                status="ok",
                sde=float(data.get("SDE", np.nan)),
                found_period=float(data.get("period", np.nan)),
                t0=float(data.get("T0", np.nan)),
                duration=float(data.get("duration", np.nan)),
                ttv_detected=bool(data.get("ttv_detected", False)),
                ttv_pvalue=float(data.get("ttv_pvalue", np.nan)),
            )
    except (OSError, subprocess.SubprocessError) as error:
        LOG.warning("TIC %s: %s", tic, error)
        result["status"] = f"failed: {type(error).__name__}"
    result.update(
        seconds=time.monotonic() - start,
        download_bytes=_downloaded(tic) - before,
        output_bytes=_bytes(folder.iterdir()),
    )
    return result


def run_pilot(rows: pd.DataFrame, out: Path = STARS, runner=subprocess.run) -> pd.DataFrame:
    limited = threading.Event()

    def one(row: dict) -> dict:
        if limited.is_set():
            return {"tic_id": row["tic_id"], "status": "skipped_after_rate_limit"}
        result = run_star(row, out, runner)
        if result["status"] == "rate_limited":
            limited.set()
        LOG.info("TIC %s %s %.0f s", result["tic_id"], result["status"], result["seconds"])
        return result

    with ThreadPoolExecutor(max_workers=MAX_REQUESTS) as pool:
        return pd.DataFrame(list(pool.map(one, rows.to_dict("records"))))


def summarize(results: pd.DataFrame, eligible: int) -> dict:
    """Measured cost and lead yield, scaled to every eligible star."""
    done = results[results.status == "ok"]
    summary = {
        "attempted": len(results),
        "completed": len(done),
        "status_counts": {k: int(v) for k, v in results.status.value_counts().items()},
        "eligible_stars": int(eligible),
    }
    if done.empty:
        return summary
    seconds, download = done.seconds.mean(), done.download_bytes.mean()
    summary.update(
        mean_seconds=round(float(seconds), 1),
        mean_download_mb=round(float(download) / 1e6, 2),
        mean_output_mb=round(float(done.output_bytes.mean()) / 1e6, 2),
        leads_sde_at_least_9=int((done.sde >= SDE_LEAD).sum()),
        ttv_detected=int(done.ttv_detected.astype(bool).sum()),
        eligible_days_at_4_jobs=round(float(eligible * seconds / MAX_REQUESTS / 86400), 2),
        eligible_download_gb=round(float(eligible * download / 1e9), 1),
    )
    return summary


def _searched_by_gallery() -> set:
    names = (p.name.split("_")[0] for p in (GALLERY_DIR / "Perren2023").rglob("*_tls.h5"))
    return {n.split("-")[-1] for n in names if n.startswith("Gaia-")}


def run(n: int = 200) -> None:
    """Select, sample and search; writes the pilot tables to ``results/``."""
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    known = pd.read_csv(RESULTS_DIR / "inventory_young.csv", dtype={"tic_id": str})
    eligible = select(spoc_targets(), members, _searched_by_gallery(), set(known.tic_id))
    chosen = sample(eligible, n)
    chosen.to_csv(RESULTS_DIR / "pilot_sample.csv", index=False)
    LOG.info("%d eligible stars, %d in the pilot", len(eligible), len(chosen))
    results = run_pilot(chosen)
    results.to_csv(RESULTS_DIR / "pilot_results.csv", index=False)
    summary = summarize(results, len(eligible))
    (RESULTS_DIR / "pilot_summary.json").write_text(json.dumps(summary, indent=2))
    LOG.info("%s", summary)
