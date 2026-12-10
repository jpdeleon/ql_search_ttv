"""Extend the per-sector gp-joint TTV search to more young Perren2023 members.

Star-sectors of members below 100 Myr with 2-minute data that the first survey
(``sector_gp``) did not search, brighter than ``--max-tmag``. Runs use the newer
Quicklook in ``.venv-null`` with ``--ttv-null`` and are saved apart from the first
6,510 searches.

    .venv/bin/python -m ttvsurvey.sector_gp_ext queue --max-tmag 11
    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.sector_gp_ext run
    .venv/bin/python -m ttvsurvey.sector_gp_ext collect
    .venv/bin/python -m ttvsurvey.sector_gp_ext export
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from ttvsurvey import sector_gp as sg
from ttvsurvey import sector_gp_null as sgn
from ttvsurvey import sector_gp_vet as sgv
from ttvsurvey.config import RESULTS_DIR, ROOT

LOG = logging.getLogger(__name__)
RUNS = ROOT / "runs" / "sector_gp_ext"
OUT = RESULTS_DIR / "sector_gp_ext"
QUEUE = OUT / "queue.csv"
TIER = 4  # after the three tiers of the first survey
TIMEOUT_S = 1800  # normal runs take 1-3 min; saturated stars can stall gp-joint


def build_queue(
    targets: pd.DataFrame, young: pd.DataFrame, searched: pd.DataFrame, max_tmag: float
) -> pd.DataFrame:
    """Unsearched star-sectors of young members, saturated stars last."""
    info = young[["tic_id", "cluster", "probability", "age_myr"]].drop_duplicates("tic_id")
    sectors = targets.drop_duplicates(["tic_id", "sector"])[["tic_id", "sector", "tmag"]]
    queue = sectors[sectors.tmag < max_tmag].merge(info, on="tic_id")
    done = set(zip(searched.tic_id, searched.sector))
    queue = queue[[key not in done for key in zip(queue.tic_id, queue.sector)]]
    queue = queue.assign(tier=TIER, saturated=queue.tmag < sg.SATURATED_TMAG)
    queue = queue.sort_values(["saturated", "tmag", "tic_id", "sector"],
                              ascending=[True, True, True, False])
    return queue.drop(columns="saturated").reset_index(drop=True)


def make_queue(max_tmag: float) -> pd.DataFrame:
    from ttvsurvey import pilot

    targets = pilot.spoc_targets()
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    young = pilot.select(targets, members, set(), set())
    searched = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
    queue = build_queue(targets, young, searched, max_tmag)
    OUT.mkdir(parents=True, exist_ok=True)
    queue.to_csv(QUEUE, index=False)
    return queue


def run(retry: tuple = ()) -> None:
    queue = pd.read_csv(QUEUE, dtype={"tic_id": str})
    sg.run_queue(queue, RUNS, retry=retry, build=sgn.command, timeout=TIMEOUT_S)


def collect() -> None:
    table = sg.collect(RUNS, QUEUE)
    table.drop(columns="path", errors="ignore").to_csv(OUT / "runs.csv", index=False)
    LOG.info("%d searches collected", len(table))


def export(runs: pd.DataFrame, dest: Path = sgv.MANUAL,
           index_path: Path = sgv.MANUAL_INDEX) -> int:
    """Add flagged star-sectors to the manual vetting folder, leaving existing rows alone."""
    old = (pd.read_csv(index_path, dtype={"tic_id": str}) if index_path.exists()
           else pd.DataFrame(columns=["folder"]))
    excluded = sgv.benchmark_hosts()
    searched = {f"TIC{t}_s{int(s):03d}" for t, s in zip(runs.tic_id, runs.sector)}
    candidates = sgv.flagged(runs)
    candidates = candidates.loc[~candidates.tic_id.map(sgv.clean_tic).isin(excluded)]
    current = {f"TIC{t}_s{int(s):03d}" for t, s in zip(candidates.tic_id, candidates.sector)}
    retired = searched - current
    retired.update(p.name for p in dest.glob("TIC*_s*") if p.name.split("_")[0][3:] in excluded)
    if not old.empty:
        old = old.loc[~old.tic_id.map(sgv.clean_tic).isin(excluded) & ~old.folder.isin(retired)]
    known = set(old.folder)
    rows = []
    for row in candidates.to_dict("records"):
        folder = f"TIC{row['tic_id']}_s{int(row['sector']):03d}"
        sgv.copy_figures(Path(row["path"]).parent, dest / folder)
        if folder in known:
            continue
        entry = {c: row[c] for c in sgv.INDEX_COLUMNS if c in row}
        rows.append({**entry, **sgv.method_agreement(row["path"]),
                     "null_verdict": sgn.null_verdict(row), "folder": folder})
    if rows:
        new = pd.DataFrame(rows).sort_values(["null_verdict", "ttv_pvalue"])
        old = pd.concat([old, new], ignore_index=True)
    sgv.finish_export(old, dest, index_path, retired)
    return len(rows)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("queue", "run", "collect", "export"))
    parser.add_argument("--max-tmag", type=float, default=11.0)
    parser.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if args.action == "queue":
        queue = make_queue(args.max_tmag)
        LOG.info("%d star-sectors of %d stars", len(queue), queue.tic_id.nunique())
    elif args.action == "run":
        sgn.check_null_revision()
        run(("failed",) if args.retry_failed else ())
    elif args.action == "collect":
        collect()
    else:
        # collect() drops the h5 paths from runs.csv, so read the saved searches again
        added = export(sg.collect(RUNS, QUEUE))
        LOG.info("added %d flagged star-sectors to %s", added, sgv.MANUAL)


if __name__ == "__main__":
    main()
