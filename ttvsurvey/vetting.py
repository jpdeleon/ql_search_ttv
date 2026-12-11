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


def transit_activity_flags(time, flux, times, *, return_assessment=False):
    """Flag possible crossing anomalies and positive excursions near fitted transits.

    A flare flag requires consecutive samples above five robust local sigmas
    outside transit within one duration of its edge. The crossing flag uses
    Quicklook's binned residual test at a shared transit duration.
    """
    from quicklook.ttv import anomalous_epochs

    scores, anomalies = anomalous_epochs(time, flux, times)
    anomalies = set(anomalies)
    flags, assessed = [], []
    for score, tt in zip(scores, times):
        sel = np.abs(time - tt.tc) <= 3 * tt.duration
        t, f = time[sel] - tt.tc, flux[sel]
        ok = np.isfinite(t) & np.isfinite(f)
        t, f = t[ok], f[ok]
        outside = np.abs(t) > tt.duration / 2
        labels = ["possible_spot_crossing"] if tt.epoch in anomalies else []
        flare_assessed = False
        if outside.sum() >= 10:
            slope, intercept = np.polyfit(t[outside], f[outside], 1)
            residual = f - (intercept + slope * t)
            median = np.median(residual[outside])
            sigma = 1.4826 * np.median(np.abs(residual[outside] - median))
            high = outside & (np.abs(t) <= 1.5 * tt.duration) & (residual - median > 5 * sigma)
            near = outside & (np.abs(t) <= 1.5 * tt.duration)
            adjacent = np.diff(t) <= 1.5 * np.median(np.diff(t))
            flare_assessed = bool(sigma > 0 and np.any(near[:-1] & near[1:] & adjacent))
            if flare_assessed and np.any(high[:-1] & high[1:] & adjacent):
                labels.append("possible_flare")
        flags.append(labels)
        assessed.append((bool(np.isfinite(score)), flare_assessed))
    return (flags, assessed) if return_assessment else flags


def correlation(x, y) -> tuple[float, float]:
    """Spearman rho and p-value; NaN when fewer than five finite pairs."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 5 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan, np.nan
    result = spearmanr(x[ok], y[ok])
    return float(result.statistic), float(result.pvalue)
