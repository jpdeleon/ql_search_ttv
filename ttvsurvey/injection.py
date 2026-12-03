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
