"""Vet per-sector gp-joint TTV flags with off-phase controls.

On active stars a timing test can reject a linear ephemeris for any set of
windows, transit or not (``results/young100/NOTES.md``). For every flagged
star-sector this reruns the same `ql run` with ``--custom-ephem`` at the found
period but shifted by 0.25, 0.5 and 0.75 in phase, so the windows hold no
transit. A flag survives only if no control passes the same p-value cut and the
real p-value is far below every control.

    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.sector_gp_vet
"""

from __future__ import annotations

import json
import logging
import os
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from ttvsurvey import sector_gp as sg
from ttvsurvey.downloads import MAX_REQUESTS

LOG = logging.getLogger(__name__)
PHASES = (0.25, 0.5, 0.75)
P_CUT = 1e-3
CONTROL_MARGIN = 100.0  # real p must be this many times smaller than every control
MIN_SDE = 7.0


def flagged(runs: pd.DataFrame) -> pd.DataFrame:
    """Star-sectors where Quicklook's raw or vetted TTV test fired on a real signal."""
    fired = runs.ttv_detected.astype(bool) | runs.ttv_detected_raw.astype(bool)
    keep = fired & (runs.SDE >= MIN_SDE) & ~runs.ttv_rotation_alias.astype(bool)
    return runs[keep].reset_index(drop=True)


def control_command(row: dict, phase: float, folder: Path, ql: Path = sg.QL) -> list[str]:
    period, duration = float(row["period"]), float(row["duration"])
    t0 = float(row["T0"]) + phase * period
    ephem = [t0, 0.001, period, 1e-5, duration, duration / 10]
    base = sg.command(str(row["tic_id"]), int(row["sector"]), folder, ql)
    return [*base, "--custom-ephem", *(f"{v:.7f}" for v in ephem)]


AGREE_R = 0.7       # a real TTV: the two timing methods move together
AGREE_CHI2 = 3.0    # and differ by no more than their errors allow


def _detrended(epochs: np.ndarray, oc: np.ndarray, err: np.ndarray) -> np.ndarray:
    """O-C with its weighted linear trend removed (the two methods use different lines)."""
    w = 1.0 / np.maximum(err, 1e-6) ** 2
    coef = np.polyfit(epochs, oc, 1, w=np.sqrt(w))
    return oc - np.polyval(coef, epochs)


def method_agreement(path: str) -> dict:
    """Compare gp-joint mid-times with Quicklook's raw-flux cubic mid-times.

    Both are taken relative to their own fitted line. Returns the Pearson r, the
    reduced chi2 of the difference, the shared epoch count and the cubic visit p-value.
    """
    from quicklook import h5io

    d = h5io.load(path)
    out = {"n_common": 0, "agree_r": np.nan, "diff_chi2": np.nan,
           "local_visit_p": float(d.get("ttv_local_visit_pvalue", np.nan))}
    e1, e2 = np.asarray(d.get("ttv_epochs", [])), np.asarray(d.get("ttv_local_epochs", []))
    if e1.size == 0 or e2.size == 0:
        return out
    usable = np.asarray(d.get("ttv_local_usable", np.ones(e2.size, bool)), bool)
    common = np.intersect1d(e1, e2[usable])
    if common.size < 4:
        out["n_common"] = int(common.size)
        return out
    i1 = np.searchsorted(e1, common)
    i2 = np.array([np.flatnonzero(e2 == c)[0] for c in common])
    oc1 = _detrended(common, np.asarray(d["ttv_oc"])[i1], np.asarray(d["ttv_tc_errs"])[i1])
    err1 = np.asarray(d["ttv_tc_errs"])[i1]
    err2 = np.asarray(d["ttv_local_err"])[i2]
    oc2 = _detrended(common, np.asarray(d["ttv_local_oc"])[i2], err2)
    diff = (oc1 - oc2) / np.sqrt(err1**2 + err2**2)
    out.update(n_common=int(common.size), agree_r=float(np.corrcoef(oc1, oc2)[0, 1]),
               diff_chi2=float(np.sum(diff**2) / (common.size - 2)))
    return out


def final_verdict(control: str, agree: dict) -> str:
    if control in ("control_also_fires", "not_separated"):
        return control
    if agree["n_common"] < 4:
        return "too_few_common_epochs"
    if agree["agree_r"] < AGREE_R or agree["diff_chi2"] > AGREE_CHI2:
        return "methods_disagree"
    return "survives"


def verdict(real_p: float, control_p: list[float]) -> str:
    finite = [p for p in control_p if np.isfinite(p)]
    if not finite:
        return "control_quiet"  # off-phase windows hold no dip above the seed S/N
    if min(finite) < P_CUT:
        return "control_also_fires"
    if real_p * CONTROL_MARGIN > min(finite):
        return "not_separated"
    return "survives"


def _run_control(row: dict, phase: float, out: Path, runner) -> float:
    folder = out / f"TIC{row['tic_id']}" / f"s{int(row['sector']):03d}" / f"off{phase:.2f}"
    folder.mkdir(parents=True, exist_ok=True)
    saved = sorted(folder.glob("*_tls.h5"))
    if not saved:
        try:
            done = runner(control_command(row, phase, folder), capture_output=True, text=True,
                          timeout=sg.TIMEOUT_S, env={**os.environ, "MPLBACKEND": "Agg"})
            (folder / "ql.log").write_text(done.stdout + done.stderr)
        except (OSError, subprocess.SubprocessError) as error:
            LOG.warning("control TIC %s: %s", row["tic_id"], error)
        saved = sorted(folder.glob("*_tls.h5"))
    if not saved:
        return np.nan
    p = sg.read_h5(saved[-1]).get("ttv_pvalue", np.nan)
    return float(p) if p is not None else np.nan


def vet(cands: pd.DataFrame, out: Path = sg.RUNS / "controls", runner=subprocess.run) -> pd.DataFrame:
    lock, rows = threading.Lock(), []

    def one(job):
        row, phase = job
        p = _run_control(row, phase, out, runner)
        with lock:
            rows.append({"tic_id": row["tic_id"], "sector": row["sector"], "phase": phase,
                         "control_p": p})

    jobs = [(r, ph) for r in cands.to_dict("records") for ph in PHASES]
    with ThreadPoolExecutor(max_workers=MAX_REQUESTS) as pool:
        list(pool.map(one, jobs))
    controls = pd.DataFrame(rows, columns=["tic_id", "sector", "phase", "control_p"])
    grouped = controls.groupby(["tic_id", "sector"]).control_p.apply(list).rename("control_ps")
    table = cands.merge(grouped.reset_index(), on=["tic_id", "sector"], how="left")
    table["verdict"] = [verdict(float(r.ttv_pvalue), r.control_ps if isinstance(r.control_ps, list) else [])
                        for r in table.itertuples()]
    table["control_ps"] = table.control_ps.map(json.dumps)
    return add_agreement(table)


def add_agreement(table: pd.DataFrame) -> pd.DataFrame:
    agree = pd.DataFrame([method_agreement(p) for p in table.path])
    table = pd.concat([table.drop(columns=agree.columns, errors="ignore").reset_index(drop=True),
                       agree], axis=1)
    table["verdict"] = [final_verdict(c, a) for c, a in
                        zip(table.verdict, agree.to_dict("records"))]
    return table


MANUAL = sg.ROOT / "for_manual_vetting"
INDEX_COLUMNS = (
    "tier", "tic_id", "sector", "cluster", "age_myr", "probability", "tmag", "period", "SDE",
    "depth_ppt", "n_ttv_transits", "ttv_pvalue", "ttv_pvalue_robust", "ttv_amplitude",
    "ttv_snr_median", "ttv_detected", "ttv_detected_raw", "Prot_ls", "odd_even_mismatch",
)


def export(cands: pd.DataFrame, dest: Path = MANUAL, vetted: pd.DataFrame | None = None) -> Path:
    """Copy each flagged star-sector's figures, h5 and log to ``dest`` with an index."""
    import shutil

    dest.mkdir(parents=True, exist_ok=True)
    index = cands[[c for c in INDEX_COLUMNS if c in cands]].copy()
    if vetted is not None and not vetted.empty:
        index = index.merge(vetted[[c for c in ("tic_id", "sector", "verdict", "control_ps", "agree_r", "diff_chi2", "n_common", "local_visit_p") if c in vetted]],
                            on=["tic_id", "sector"], how="left")
    index["folder"] = [f"TIC{t}_s{int(s):03d}" for t, s in zip(index.tic_id, index.sector)]
    for row in cands.itertuples():
        src = Path(row.path).parent
        target = dest / f"TIC{row.tic_id}_s{int(row.sector):03d}"
        target.mkdir(exist_ok=True)
        for f in src.iterdir():
            if f.is_file():
                shutil.copy2(f, target / f.name)
    index = index.sort_values(["ttv_detected", "tier", "ttv_pvalue"], ascending=[False, True, True])
    index.to_csv(dest / "index.csv", index=False)
    return dest


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if len(os.sys.argv) > 1 and os.sys.argv[1] == "export":
        runs = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
        vetted_path = sg.OUT / "vetted.csv"
        vetted = pd.read_csv(vetted_path, dtype={"tic_id": str}) if vetted_path.exists() else None
        cands = flagged(runs)
        export(cands, vetted=vetted)
        LOG.info("exported %d flagged star-sectors to %s", len(cands), MANUAL)
        return
    runs = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
    cands = flagged(runs)
    LOG.info("%d flagged star-sectors of %d", len(cands), len(runs))
    table = vet(cands)
    table.to_csv(sg.OUT / "vetted.csv", index=False)
    LOG.info("%s", table.verdict.value_counts().to_dict())


if __name__ == "__main__":
    main()
