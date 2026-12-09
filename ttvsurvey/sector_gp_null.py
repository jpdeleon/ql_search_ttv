"""Rerun the flagged star-sectors with Quicklook's empirical null (``--ttv-null``).

Only the star-sectors in ``results/sector_gp/vetted.csv`` are repeated, plus
TOI-580.01 (not in the survey queue) at its catalogue ephemeris. The runs use a
separate environment, ``.venv-null``, so ``.venv-pilot`` and the original 6,510
searches stay reproducible.

    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.sector_gp_null run
    .venv/bin/python -m ttvsurvey.sector_gp_null collect
"""

from __future__ import annotations

import argparse
import json
import logging
import subprocess
from pathlib import Path

import pandas as pd

from ttvsurvey import sector_gp as sg
from ttvsurvey.config import BTJD_OFFSET, ROOT
from ttvsurvey.provenance import QUICKLOOK_NULL_REVISION

LOG = logging.getLogger(__name__)
QL_NULL = ROOT / ".venv-null" / "bin" / "ql"
RUNS = ROOT / "runs" / "sector_gp_null"
OUT = sg.OUT
CLONES = {"original": ROOT / "runs" / "pilot" / "quicklook",
          "null": ROOT / "runs" / "null" / "quicklook"}
INJECTIONS = 20
TIMEOUT_S = 3600  # 23 extra timing fits on top of a normal run
P_CUT = 0.01  # same cut as Quicklook's slope and rotation-phase rejections

TOI580_TIC = "81419525"
TOI580_RUNS = ROOT / "runs" / "toi580_null"
TOI580_T0_BJD, TOI580_PERIOD, TOI580_DURATION_H = 2460012.427542, 1.5498373, 2.729


def command(tic: str, sector: int, folder: Path, ql: Path = QL_NULL) -> list[str]:
    return [*sg.command(tic, sector, folder, ql), "--ttv-null", str(INJECTIONS)]


def toi580_command(tic: str, sector: int, folder: Path, ql: Path = QL_NULL) -> list[str]:
    duration = TOI580_DURATION_H / 24
    ephem = [TOI580_T0_BJD - BTJD_OFFSET, 0.001, TOI580_PERIOD, 1e-5, duration, duration / 10]
    return [*command(tic, sector, folder, ql), "--custom-ephem", *(f"{v:.7f}" for v in ephem)]


def queue_from(vetted: pd.DataFrame) -> pd.DataFrame:
    return vetted[["tic_id", "sector", "tier"]].reset_index(drop=True)


def _untested(row: dict) -> bool:
    """No off-phase control and no injection could be timed."""
    if not pd.isna(row["ttv_null_injection_reaches"]):
        return False
    controls = str(row["ttv_null_control_statistics"]).split(";")
    return all(pd.isna(float(value)) for value in controls)


def null_verdict(row: dict) -> str:
    """The first empirical-null check a rerun fails, whatever Quicklook's other vetoes say."""
    if not bool(row["ttv_null_ran"]):
        return "no_raw_detection"
    if bool(row["ttv_null_control_fires"]):
        return "control_fires"
    if row["ttv_null_injection_reaches"] is True:
        return "injection_reaches"
    if row["ttv_oc_slope_p"] < P_CUT:
        return "follows_slope"
    if row["ttv_oc_rotation_p"] < P_CUT:
        return "follows_rotation"
    return "untested" if _untested(row) else "passes_null"


def compare(vetted: pd.DataFrame, new: pd.DataFrame) -> pd.DataFrame:
    """Old verdict and p-value next to the rerun's, one row per flagged star-sector."""
    old = vetted[["tic_id", "sector", "tier", "verdict", "ttv_pvalue_robust"]].rename(
        columns={"verdict": "old_verdict", "ttv_pvalue_robust": "old_pvalue_robust"})
    table = old.merge(new.drop(columns="tier", errors="ignore"), on=["tic_id", "sector"],
                      how="left")
    verdicts = [
        "missing" if pd.isna(row["ttv_detected_raw"]) else null_verdict(row)
        for row in table.to_dict("records")
    ]
    return table.assign(null_verdict=verdicts)


def quicklook_versions(clones: dict = CLONES) -> dict:
    """Commit of each Quicklook clone the survey ran."""
    return {
        name: subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], check=True,
                             capture_output=True, text=True).stdout.strip()
        for name, path in clones.items()
    }


def _toi580_sectors() -> list[int]:
    from ttvsurvey import pilot

    targets = pilot.spoc_targets()
    return sorted(set(targets[targets.tic_id.astype(str) == TOI580_TIC].sector.astype(int)))


def _load_vetted() -> pd.DataFrame:
    return pd.read_csv(OUT / "vetted.csv", dtype={"tic_id": str})


def check_null_revision() -> None:
    revision = quicklook_versions({"null": CLONES["null"]})["null"]
    if revision != QUICKLOOK_NULL_REVISION:
        raise ValueError(f"Survey calibration requires Quicklook {QUICKLOOK_NULL_REVISION}, "
                         f"but {CLONES['null']} is at {revision}")


def run(retry: tuple = ()) -> None:
    check_null_revision()
    queue = queue_from(_load_vetted())
    sg.run_queue(queue, RUNS, retry=retry, build=command, timeout=TIMEOUT_S)
    toi = pd.DataFrame({"tic_id": TOI580_TIC, "sector": _toi580_sectors(), "tier": 1})
    LOG.info("TOI-580.01: sectors %s", list(toi.sector))
    sg.run_queue(toi, TOI580_RUNS, retry=retry, build=toi580_command, timeout=TIMEOUT_S)


def collect() -> None:
    table = compare(_load_vetted(), sg.collect(RUNS))
    table.drop(columns="path", errors="ignore").to_csv(OUT / "null_rerun.csv", index=False)
    toi = sg.collect(TOI580_RUNS)
    toi.drop(columns="path", errors="ignore").to_csv(OUT / "null_toi580.csv", index=False)
    (OUT / "quicklook_versions.json").write_text(
        json.dumps(quicklook_versions(), indent=2) + "\n")
    LOG.info("\n%s", pd.crosstab(table.old_verdict, table.null_verdict))


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "collect"))
    parser.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if args.action == "run":
        run(("failed",) if args.retry_failed else ())
    else:
        collect()


if __name__ == "__main__":
    main()
