"""Step 6: mid-times, weighted linear ephemeris, O-C and local visit evidence.

All array times are BTJD (BJD TDB - 2457000); tables report full BJD (TDB).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from quicklook.ttv import (
    TransitTime,
    fit_transit_times,
    inflate_errors,
    red_noise_beta,
    ttv_statistics,
)
from quicklook.ttv_local import run_local_ttv

from ttvsurvey.config import BTJD_OFFSET, MINUTES_PER_DAY, SETTINGS


@dataclass(frozen=True)
class Ephem:
    period: float
    t0: float  # BTJD
    duration: float  # days


@dataclass(frozen=True)
class Timing:
    times: tuple[TransitTime, ...]
    beta: float
    summary: dict
    epochs: pd.DataFrame


def _epoch_table(times: tuple[TransitTime, ...], oc: np.ndarray) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "epoch": [t.epoch for t in times],
            "tc_bjd": [t.tc + BTJD_OFFSET for t in times],
            "tc_err": [t.tc_err for t in times],
            "oc_min": oc * MINUTES_PER_DAY if oc.size == len(times) else np.nan,
            "depth": [t.depth for t in times],
            "duration_h": [t.duration * 24 for t in times],
            "snr": [t.snr for t in times],
        }
    )


def time_planet(time: np.ndarray, flux_flat: np.ndarray, ephem: Ephem) -> Timing:
    """Fit every covered transit of ``ephem`` in the flattened light curve."""
    ok = np.isfinite(time) & np.isfinite(flux_flat)
    t, f = time[ok], flux_flat[ok]
    raw = fit_transit_times(t, f, ephem.period, ephem.t0, ephem.duration)
    beta = red_noise_beta(t, f, ephem.period, ephem.t0, ephem.duration) if raw else 1.0
    times = inflate_errors(raw, beta)
    stats = ttv_statistics(times)
    snr_median = float(np.median([x.snr for x in times])) if times else np.nan
    fitted = stats.ephemeris
    summary = {
        "n_timed": len(times),
        "beta": beta,
        "pvalue": stats.pvalue,
        "pvalue_robust": stats.pvalue_robust,
        "ttv_detected_raw": stats.detected,
        "amplitude_min": stats.amplitude * MINUTES_PER_DAY,
        "snr_median": snr_median,
        "period_fit": fitted.period if fitted else np.nan,
        "t0_fit_bjd": fitted.t0 + BTJD_OFFSET if fitted else np.nan,
        "planet_route_pass": bool(
            stats.detected
            and fitted
            and abs(fitted.period / ephem.period - 1) < SETTINGS.period_tolerance
            and snr_median >= SETTINGS.snr_median_min
        ),
    }
    return Timing(times, beta, summary, _epoch_table(times, stats.oc))


def local_visits(
    time: np.ndarray, flux_raw: np.ndarray, ephem: Ephem, n_injections: int = 10
) -> tuple[dict, pd.DataFrame]:
    """Raw-flux per-visit offsets from the input ephemeris with calibrated errors."""
    result = run_local_ttv(
        time,
        flux_raw,
        ephem.period,
        ephem.t0,
        ephem.duration,
        n_injections=n_injections,
        seed=SETTINGS.seed,
    )
    if result is None:
        return {"n_usable_visits": 0, "local_visit_pvalue": np.nan}, pd.DataFrame()
    usable = result.usable_visits()
    rows = pd.DataFrame(
        {
            "visit": [v.visit for v in usable],
            "t_mid_bjd": [v.t_mid + BTJD_OFFSET for v in usable],
            "n_epochs": [len(v.epochs) for v in usable],
            "fitted_epochs": [",".join(map(str, v.epochs)) for v in usable],
            "offset_min": [v.fit.offset * MINUTES_PER_DAY for v in usable],
            "err_min": [v.err * MINUTES_PER_DAY for v in usable],
            "snr": [v.fit.snr for v in usable],
        }
    )
    summary = {
        "n_usable_visits": len(usable),
        "local_visit_pvalue": result.visit_pvalue,
    }
    return summary, rows
