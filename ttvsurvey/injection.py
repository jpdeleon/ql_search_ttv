"""Step 6: inject constant and variable-time transits before detrending."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from quicklook.ttv import trapezoid


@dataclass(frozen=True)
class InjectionSpec:
    period: float
    t0: float
    duration: float  # days
    depth: float  # fraction
    amplitude: float = 0.0  # TTV semi-amplitude, days
    super_period: float = np.inf
    phase: float = 0.0  # radians


def injected_times(time: np.ndarray, spec: InjectionSpec) -> np.ndarray:
    """Mid-times of every epoch whose linear time falls inside the data span."""
    lo = int(np.ceil((np.nanmin(time) - spec.t0) / spec.period))
    hi = int(np.floor((np.nanmax(time) - spec.t0) / spec.period))
    linear = spec.t0 + spec.period * np.arange(lo, hi + 1)
    shift = spec.amplitude * np.sin(
        2 * np.pi * (linear - spec.t0) / spec.super_period + spec.phase
    )
    return linear + shift


def inject(time: np.ndarray, flux: np.ndarray, spec: InjectionSpec) -> np.ndarray:
    """A new flux array with the injected transits multiplied in."""
    out = np.array(flux, dtype=float, copy=True)
    for tc in injected_times(time, spec):
        near = np.abs(time - tc) < spec.duration
        out = np.where(
            near, out * (1 - spec.depth * trapezoid(time, tc, spec.duration)), out
        )
    return out


def residual_timing_range(spec, epochs, errors=None):
    """Injected peak-to-peak O−C in minutes after refitting a linear ephemeris."""
    epochs = np.asarray(epochs, dtype=float)
    if len(epochs) < 3:
        return None
    shifts = spec.amplitude * np.sin(2 * np.pi * epochs * spec.period / spec.super_period + spec.phase) * 1440
    design = np.column_stack([np.ones(len(epochs)), epochs - epochs.mean()])
    weights = np.ones(len(epochs)) if errors is None else 1 / np.asarray(errors)
    trend = design @ np.linalg.lstsq(design * weights[:, None], shifts * weights, rcond=None)[0]
    return float(np.ptp(shifts - trend))


def fit_timing_amplitude(pairs, period, super_period, phase):
    """Fit signed sinusoid amplitude (minutes) at fixed modulation and phase, with a free ephemeris."""
    if len(pairs) < 4:
        return None, None
    epoch = np.array([p["injected_epoch"] for p in pairs], dtype=float)
    error = np.array([p["measured_err_min"] for p in pairs])
    # Subtract a linear ephemeris before solving, to keep the response in minutes.
    t0 = pairs[0]["injected_tc_btjd"]
    residual = np.array([1440 * (p["injected_tc_btjd"] - t0 - period * (e - epoch[0]))
                         + p["difference_min"] for e, p in zip(epoch, pairs)])
    wave = np.sin(2 * np.pi * epoch * period / super_period + phase)
    design = np.column_stack([np.ones(len(epoch)), epoch - epoch.mean(), wave]) / error[:, None]
    coeff, _, rank, _ = np.linalg.lstsq(design, residual / error, rcond=None)
    if rank < 3:
        return None, None
    # Propagate the quoted independent timing errors through the weighted fit.
    return float(coeff[2]), float(np.linalg.norm(np.linalg.pinv(design)[2]))


def score_midtimes(time, spec, timings):
    """Match measured mid-times to sampled injected transits within half a duration."""
    time = np.sort(np.asarray(time, dtype=float))
    centers = injected_times(time, spec)
    half = spec.duration / 2
    covered = time.searchsorted(centers + half) > time.searchsorted(centers - half, side="right")
    centers = centers[covered]
    nearest = {}
    for timing in timings:
        tc, err = timing["tc_btjd"], timing["tc_err_days"]
        if not len(centers) or not (np.isfinite(tc) and np.isfinite(err) and err > 0):
            continue
        i = int(np.argmin(abs(centers - tc)))
        delta = float(tc - centers[i])
        if abs(delta) <= half and (i not in nearest or abs(delta) < abs(nearest[i][0])):
            nearest[i] = (delta, err, timing["epoch"])
    pairs = []
    for i, (delta, err, measured_epoch) in sorted(nearest.items()):
        epoch = int(np.rint((centers[i] - spec.t0) / spec.period))
        pairs.append(dict(injected_epoch=epoch, measured_epoch=measured_epoch,
                          injected_tc_btjd=float(centers[i]), difference_min=delta * 1440,
                          measured_err_min=err * 1440))
    result = dict(sampled_injected_epochs=len(centers), matched_epochs=len(pairs), pairs=pairs)
    if pairs:
        result["median_absolute_difference_min"] = float(np.median([abs(p["difference_min"]) for p in pairs]))
    if len(pairs) >= 3:
        result["injected_oc_peak_to_peak_after_linear_fit_min"] = residual_timing_range(
            spec, [p["injected_epoch"] for p in pairs], [p["measured_err_min"] for p in pairs])
    return result
