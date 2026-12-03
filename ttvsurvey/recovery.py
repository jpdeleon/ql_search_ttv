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


def compare_midtimes(
    ours: pd.DataFrame, published: pd.DataFrame, period: float
) -> pd.DataFrame:
    """Differences (minutes) for transits sharing a cycle. Both in BJD (TDB).

    Cycles match when the two mid-times differ by less than a quarter period.
    """
    rows = []
    for obs in ours.itertuples():
        delta = obs.tc_bjd - published.tc_bjd.to_numpy()
        if delta.size == 0:
            continue
        i = int(np.argmin(np.abs(delta)))
        if abs(delta[i]) > period / 4:
            continue
        pub = published.iloc[i]
        rows.append(
            {
                "tc_bjd": obs.tc_bjd,
                "published_bjd": pub.tc_bjd,
                "diff_min": delta[i] * MINUTES_PER_DAY,
                "diff_err_min": np.hypot(obs.tc_err, pub.tc_err) * MINUTES_PER_DAY,
            }
        )
    return pd.DataFrame(
        rows, columns=["tc_bjd", "published_bjd", "diff_min", "diff_err_min"]
    )
