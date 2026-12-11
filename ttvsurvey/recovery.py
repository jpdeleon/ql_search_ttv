"""Steps 2-3: score recovery of established TTVs as separate outcomes."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ttvsurvey.config import MINUTES_PER_DAY, SETTINGS

ALIASES = (0.5, 2.0, 1 / 3, 3.0)


def classify_period(found: float, true: float, tol: float = SETTINGS.period_tolerance) -> str:
    if not np.isfinite(found):
        return "mismatch"
    if abs(found / true - 1) < tol:
        return "P"
    for factor in ALIASES:
        if abs(found / (true * factor) - 1) < tol:
            return f"alias x{factor:.3g}"
    return "mismatch"


def comparable_photometric_times(table: pd.DataFrame) -> pd.DataFrame:
    """Exclude explicitly unverified clocks and ineligible measurements from timing residuals."""
    if "time_standard" in table:
        table = table[~table.time_standard.fillna("").str.contains("unspecified", case=False)]
    if "use_for_photometric_comparison" in table:
        table = table[table.use_for_photometric_comparison.ne(False)]
    return table


def compare_midtimes(
    ours: pd.DataFrame, published: pd.DataFrame, period: float
) -> pd.DataFrame:
    """Differences (minutes) for transits sharing a cycle. Both in BJD (TDB).

    Cycles match when the two mid-times differ by less than a quarter period.
    """
    metadata = [key for key in ("reference", "shared_photometry", "published_epoch") if key in published]
    rows = []
    observed = ours.dropna(subset=["tc_bjd"]) if not ours.empty else ours
    if not observed.empty and not published.empty and np.isfinite(period) and period > 0:
        measured = observed.tc_bjd.to_numpy()
        for _, pub in published.dropna(subset=["tc_bjd"]).iterrows():
            delta = measured - pub.tc_bjd
            i = int(np.argmin(np.abs(delta)))
            if abs(delta[i]) > period / 4:
                continue
            obs = observed.iloc[i]
            rows.append(
                {
                    **{key: pub[key] for key in metadata},
                    "tc_bjd": obs.tc_bjd,
                    "published_bjd": pub.tc_bjd,
                    "diff_min": delta[i] * MINUTES_PER_DAY,
                    "diff_err_min": np.hypot(obs.tc_err, pub.tc_err) * MINUTES_PER_DAY,
                }
            )
    return pd.DataFrame(
        rows, columns=["tc_bjd", "published_bjd", "diff_min", "diff_err_min", *metadata]
    )
