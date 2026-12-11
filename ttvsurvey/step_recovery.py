"""Step 2: recover established TTVs from saved photometry.

Mature benchmarks reuse the gallery's Quicklook light curves and blind TLS
solution. Published mid-times are compared when ``data/published/<planet>.csv``
(tc_bjd, tc_err, reference, shared_photometry; BJD TDB) exists.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from quicklook import h5io

from ttvsurvey.config import GALLERY_DIR, RESULTS_DIR, ROOT
from ttvsurvey.recovery import classify_period, comparable_photometric_times, compare_midtimes
from ttvsurvey.step_timing import slug
from ttvsurvey.timing import Ephem, time_planet

LOG = logging.getLogger(__name__)
BENCH = GALLERY_DIR / "benchmarks" / "05_ttv"
PUBLISHED = ROOT / "data" / "published"


def published_comparison(
    planet: str, epochs: pd.DataFrame, period: float, table: str = "", run: str = ""
) -> dict:
    path = PUBLISHED / f"{slug(table or planet)}.csv"
    label = slug(planet) + (f"_{slug(run)}" if run else "")
    output = RESULTS_DIR / f"midtimes_{label}.csv"
    if not path.exists():
        output.unlink(missing_ok=True)
        return {"published_status": "no published table on disk", "n_matched": 0}
    published = comparable_photometric_times(pd.read_csv(path))
    matched = compare_midtimes(epochs, published, period)
    matched.to_csv(output, index=False)
    if epochs.empty:
        return {"published_status": "no measured epochs", "n_matched": 0}
    if published.empty:
        return {"published_status": "no eligible photometric reference times", "n_matched": 0}
    if matched.empty:
        return {"published_status": "no shared cycle", "n_matched": 0}
    with_errors = matched[matched.diff_err_min.gt(0) & np.isfinite(matched.diff_err_min)]
    pull = with_errors.diff_min / with_errors.diff_err_min
    return {
        "published_status": "compared (" + ", ".join(matched.reference.unique()) + ")",
        "n_matched": matched.tc_bjd.nunique(),
        "n_measurement_pairs": len(matched),
        "n_matched_with_errors": with_errors.tc_bjd.nunique(),
        "median_abs_diff_min": float(matched.diff_min.abs().median()),
        "reduced_chi2": float(np.mean(pull**2)),
        "shared_photometry": ", ".join(matched.shared_photometry.astype(str).unique()),
    }


def _outcomes(planet: str, run: str, timing, period: float, found: float) -> dict:
    stats = timing.summary
    return {
        "planet": planet,
        "run": run,
        "period_class": classify_period(found, period),
        "found_period": found,
        "usable_timings": stats["n_timed"],
        "rejects_linear": stats["ttv_detected_raw"],
        "amplitude_min": stats["amplitude_min"],
        "pvalue": stats["pvalue"],
        "pvalue_robust": stats["pvalue_robust"],
        **published_comparison(planet, timing.epochs, period, run=run),
    }


def gallery_rows() -> list[dict]:
    expected = pd.read_csv(BENCH / "expected.csv", dtype={"tic": str})
    rows = []
    for item in expected.itertuples():
        files = sorted((BENCH / "results").glob(f"TIC{item.tic}_*_tls.h5"))
        if not files:
            rows.append({"planet": item.planet, "run": "missing saved photometry"})
            continue
        data = h5io.load(str(files[0]))
        time, flat = np.asarray(data["time_flat"]), np.asarray(data["flux_flat"])
        blind = Ephem(float(data["period"]), float(data["T0"]), float(data["duration"]))
        runs = [("blind", blind)]
        has_planet = np.isfinite(item.P)  # some controls list no planet
        if has_planet:
            runs.append(("targeted", Ephem(item.P, item.T0, item.Tdur_h / 24)))
        planet = item.planet if has_planet else item.system
        for run, ephem in runs:
            timing = time_planet(time, flat, ephem)
            row = _outcomes(planet, run, timing, item.P, ephem.period)
            rows.append({**row, "system": item.system, "role": item.role, "product": files[0].name})
            timing.epochs.to_csv(
                RESULTS_DIR / "recovery_epochs" / f"{slug(planet)}_{run}.csv", index=False
            )
    return rows


def run() -> None:
    (RESULTS_DIR / "recovery_epochs").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(gallery_rows()).to_csv(RESULTS_DIR / "recovery_gallery.csv", index=False)
    LOG.info("gallery recovery written to %s", RESULTS_DIR)
