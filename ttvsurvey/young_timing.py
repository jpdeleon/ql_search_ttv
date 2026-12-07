"""Time one young-search signal on a stitched light curve.

Refines the ephemeris across all sectors first: a single-sector period drifts
too far over several years to seed timing.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from ttvsurvey import lightcurves as lcm
from ttvsurvey.blends import _depth, _windows, odd_even, secondary_depth
from ttvsurvey.config import BTJD_OFFSET, SETTINGS
from ttvsurvey.step_timing import covered_count, rotation_period, vet
from ttvsurvey.timing import Ephem, local_visits, time_planet

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PERIOD_RANGE = 0.006  # fractional half-width searched around the starting period
OVERSAMPLE = 5


def refine(lc: lcm.LightCurve, start: Ephem) -> Ephem:
    """Best box-shaped period near the starting value, using all sectors."""
    # An empty ephemeris list means nothing is masked on this first pass.
    flat = lcm.detrend(lc, [], start.duration)
    ok = np.isfinite(flat)
    time, flux = lc.time[ok], flat[ok]
    low, high = (start.period * (1 + s * PERIOD_RANGE) for s in (-1, 1))
    step = start.duration / (np.ptp(time) * OVERSAMPLE)  # fractional period step
    periods = np.arange(low, high, start.period * step)
    durations = start.duration * np.array([0.6, 0.8, 1.0, 1.25])
    power = BoxLeastSquares(time, flux).power(periods, durations, objective="snr")
    best = int(np.argmax(power.power))
    return Ephem(
        float(power.period[best]),
        float(power.transit_time[best]),
        float(power.duration[best]),
    )


def sector_depths(lc: lcm.LightCurve, flat: np.ndarray, ephem: Ephem) -> pd.DataFrame:
    rows = []
    for number in np.unique(lc.sector):
        sel = (lc.sector == number) & np.isfinite(flat)
        _, inside, outside = _windows(lc.time[sel], ephem.period, ephem.t0, ephem.duration)
        depth, error = _depth(flat[sel], inside, outside)
        rows.append({"sector": int(number), "depth_ppt": depth * 1e3, "err_ppt": error * 1e3})
    return pd.DataFrame(rows)


def plot(lc, flat, ephem: Ephem, epochs: pd.DataFrame, depths: pd.DataFrame, path: Path) -> None:
    """Folded transit, O-C and per-sector depth."""
    fig, (fold, oc, dep) = plt.subplots(3, 1, figsize=(10, 11))
    phase = (lc.time - ephem.t0 + ephem.period / 2) % ephem.period - ephem.period / 2
    near = (np.abs(phase) < 4 * ephem.duration) & np.isfinite(flat)
    fold.plot(phase[near] * 24, flat[near], ".", ms=1, alpha=0.2, color="0.4")
    edges = np.linspace(-4, 4, 81) * ephem.duration
    index = np.digitize(phase[near], edges)
    binned = [np.median(flat[near][index == i]) if np.any(index == i) else np.nan for i in range(1, 81)]
    fold.plot((edges[:-1] + edges[1:]) * 12, binned, "o", ms=3, color="C3")
    fold.set(xlabel="hours from mid-transit", ylabel="flattened flux")
    fold.set_ylim(*np.nanpercentile(flat[near], [0.5, 99.5]))
    if len(epochs):
        oc.errorbar(epochs.tc_bjd - BTJD_OFFSET, epochs.oc_min, epochs.tc_err * 1440, fmt=".")
    oc.axhline(0, color="0.6", lw=0.8)
    oc.set(xlabel="BTJD", ylabel="O - C (min)")
    dep.errorbar(depths.sector, depths.depth_ppt, depths.err_ppt, fmt="o")
    dep.axhline(0, color="0.6", lw=0.8)
    dep.set(xlabel="sector", ylabel="depth (ppt)")
    fig.suptitle(path.stem)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def analyse(tic: int, author: str, lc: lcm.LightCurve, start: Ephem, out: Path) -> dict:
    """Refine, time, test visits and vet; writes tables and a plot under ``out``."""
    ephem = refine(lc, start)
    flat = lcm.detrend(lc, [ephem], ephem.duration)
    timing = time_planet(lc.time, flat, ephem)
    visit_summary, visits = local_visits(lc.time, lc.flux, ephem)
    prot = rotation_period(lc.time, lc.flux, lcm.transit_mask(lc.time, [ephem]))
    depths = sector_depths(lc, flat, ephem)
    stem = out / f"TIC{tic}_{author}"
    timing.epochs.to_csv(f"{stem}_epochs.csv", index=False)
    visits.to_csv(f"{stem}_visits.csv", index=False)
    depths.to_csv(f"{stem}_depths.csv", index=False)
    plot(lc, flat, ephem, timing.epochs, depths, Path(f"{stem}.png"))
    args = (lc.time, flat, ephem.period, ephem.t0, ephem.duration)
    return {
        "tic_id": tic,
        "author": author,
        "sectors": " ".join(map(str, lc.meta["sectors"])),
        "period": ephem.period,
        "t0_bjd": ephem.t0 + BTJD_OFFSET,
        "duration_h": ephem.duration * 24,
        "n_covered": covered_count(lc.time, ephem),
        "prot": prot,
        **timing.summary,
        **visit_summary,
        "visit_route_pass": bool(
            visit_summary["n_usable_visits"] >= SETTINGS.min_visits_visit_route
            and visit_summary["local_visit_pvalue"] < SETTINGS.pvalue_max
        ),
        **odd_even(*args),
        **secondary_depth(*args),
        **vet(lc, ephem, timing, prot),
    }
