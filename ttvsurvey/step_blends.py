"""Run the step 7 blend checks on every reviewed signal and count the trials.

Writes ``results/blend_checks.csv`` and ``results/trial_accounting.json``.
Targets are processed one at a time to stay within MAST rate limits.
"""

from __future__ import annotations

import json
import logging

import numpy as np
import pandas as pd

from ttvsurvey import lightcurves as lcm
from ttvsurvey.blends import centroid_offset, odd_even, secondary_depth, trial_account
from ttvsurvey.config import RESULTS_DIR, SETTINGS
from ttvsurvey.downloads import with_backoff
from ttvsurvey.step_timing import ephemeris, first_light_curve

LOG = logging.getLogger(__name__)
MAX_SECTORS = 3
CUTOUT = 11
PIXEL_ARCSEC = 21.0


def _pixel_files(tic: int):
    """Up to MAX_SECTORS target pixel files, or full-frame cutouts."""
    import lightkurve as lk

    search = lk.search_targetpixelfile(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)
    if len(search):
        search = search[[str(n).strip() == str(tic) for n in search.target_name]]
    if len(search):
        return [search[i].download() for i in range(min(len(search), MAX_SECTORS))]
    cut = lk.search_tesscut(f"TIC {tic}")
    return [cut[i].download(cutout_size=CUTOUT) for i in range(min(len(cut), MAX_SECTORS))]


def difference_offsets(tic: int, ra: float, dec: float, ephem) -> list[float]:
    """Per-sector offset (arcsec) between the star and the dimming source."""
    offsets = []
    for tpf in _pixel_files(tic):
        time = np.asarray(tpf.time.value, float)
        distance = np.abs((time - ephem.t0 + ephem.period / 2) % ephem.period - ephem.period / 2)
        x, y = tpf.wcs.all_world2pix(ra, dec, 0)
        pixels = centroid_offset(
            np.asarray(getattr(tpf.flux, "value", tpf.flux), float),
            distance < 0.4 * ephem.duration,
            (distance > ephem.duration) & (distance < 3 * ephem.duration),
            (float(x), float(y)),
        )
        if np.isfinite(pixels):
            offsets.append(pixels * PIXEL_ARCSEC)
    return offsets


def check(row) -> dict:
    """All checks for one signal; a failure is recorded, never raised."""
    out = {"planet_id": row.planet_id, "tic_id": row.tic_id}
    try:
        ephem = ephemeris(row)
        lc = first_light_curve(int(row.tic_id))
        flat = lcm.detrend(lc, [ephem], ephem.duration)
        args = (lc.time, flat, ephem.period, ephem.t0, ephem.duration)
        out.update(odd_even(*args), **secondary_depth(*args))
        offsets = with_backoff(
            lambda: difference_offsets(int(row.tic_id), row.ra, row.dec, ephem)
        )
        out.update(
            n_difference_sectors=len(offsets),
            centroid_offset_arcsec=float(np.median(offsets)) if offsets else np.nan,
            status="ok",
        )
    except Exception as error:
        LOG.exception("%s blend checks failed", row.planet_id)
        out["status"] = f"failed: {type(error).__name__}"
    return out


def accounting() -> dict:
    """Trials in the discovery sample against the injected constant-period controls."""
    timing = pd.read_csv(RESULTS_DIR / "discovery_timing.csv")
    trials = pd.read_csv(RESULTS_DIR / "injection_trials.csv")
    constant = trials[(trials.amplitude_min == 0) & (trials.status == "ok")]
    return trial_account(
        n_planet_tests=int(timing.pvalue.notna().sum()),
        n_visit_tests=int(timing.local_visit_pvalue.notna().sum()),
        planet_rate=float(constant.planet_route.astype(bool).mean()),
        visit_rate=float(constant.visit_route.astype(bool).mean()),
        alpha=SETTINGS.pvalue_max,
    )


def run() -> None:
    review = pd.read_csv(RESULTS_DIR / "review_table.csv", dtype={"tic_id": str})
    rows = []
    for i, row in enumerate(review.itertuples(), 1):
        rows.append(check(row))
        LOG.info("%d/%d %s %s", i, len(review), row.planet_id, rows[-1]["status"])
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "blend_checks.csv", index=False)
    (RESULTS_DIR / "trial_accounting.json").write_text(json.dumps(accounting(), indent=2))
