"""Step 7: automated checks on a surviving timing signal.

These flag problems; they do not replace inspecting the transits by eye.
"""

from __future__ import annotations

import numpy as np
from quicklook.ttv import DURATION_RANGE, TransitTime, ttv_statistics
from scipy.stats import spearmanr

from ttvsurvey.config import SETTINGS

GAP_DAYS = 0.1
MIN_COVERAGE = 0.9


def split_visit_ids(tcs, gap: float = SETTINGS.visit_gap_days) -> np.ndarray:
    tcs = np.asarray(tcs, dtype=float)
    if tcs.size == 0:
        return np.array([], dtype=int)
    return np.concatenate([[0], np.cumsum(np.diff(tcs) > gap)]).astype(int)


def _significant(times) -> bool:
    return len(times) >= SETTINGS.min_transits and bool(
        ttv_statistics(times).pvalue < SETTINGS.pvalue_max
    )


def drop_tests(times: tuple[TransitTime, ...]) -> dict:
    """Does the departure survive dropping any one epoch, or any one visit?"""
    visits = split_visit_ids([t.tc for t in times])
    survives_epoch = _significant(times) and all(
        _significant(times[:i] + times[i + 1 :]) for i in range(len(times))
    )
    n_visits = int(visits.max() + 1) if visits.size else 0
    survives_visit = None
    if n_visits > 1:
        survives_visit = all(
            _significant(tuple(t for t, v in zip(times, visits) if v != k))
            for k in range(n_visits)
        )
    return {
        "n_visits": n_visits,
        "survives_drop_epoch": bool(survives_epoch),
        "survives_drop_visit": survives_visit,
    }


def duration_pinned(durations, reference: float, margin: float = 0.02) -> np.ndarray:
    """Fits stuck at a duration bound, typical of spot or flare residuals."""
    ratio = np.asarray(durations, float) / reference
    low, high = DURATION_RANGE
    return (ratio <= low * (1 + margin)) | (ratio >= high * (1 - margin))


def event_flags(
    time: np.ndarray, tc: float, duration: float, momentum_dumps
) -> list[str]:
    """Data-quality flags for one transit."""
    time = np.sort(time[np.isfinite(time)])
    cadence = float(np.median(np.diff(time)))
    flags = []
    inside = np.sum(np.abs(time - tc) <= duration / 2)
    if inside < MIN_COVERAGE * duration / cadence:
        flags.append("partial")
    near = time[np.abs(time - tc) <= 1.5 * duration]
    if near.size < 2 or np.max(np.diff(near)) > GAP_DAYS or (
        near.size < MIN_COVERAGE * 3 * duration / cadence
    ):
        flags.append("gap_edge")
    if any(abs(d - tc) <= duration for d in momentum_dumps):
        flags.append("momentum_dump")
    return flags


def correlation(x, y) -> tuple[float, float]:
    """Spearman rho and p-value; NaN when fewer than five finite pairs."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 5 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan, np.nan
    result = spearmanr(x[ok], y[ok])
    return float(result.statistic), float(result.pvalue)
