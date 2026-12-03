"""Step 7: eclipsing-binary and blend checks, and step 8 trial accounting."""

from __future__ import annotations

import numpy as np

MAX_OFFSET_ARCSEC = 21.0  # one TESS pixel
MAX_SECONDARY_SIGMA = 3.0
CENTROID_RADIUS = 4.0  # pixels around the target searched for the dimming source


def _depth(flux: np.ndarray, inside: np.ndarray, outside: np.ndarray) -> tuple[float, float]:
    """(depth, error) of the in-transit points against the nearby baseline."""
    if inside.sum() < 3 or outside.sum() < 3:
        return np.nan, np.nan
    depth = np.median(flux[outside]) - np.median(flux[inside])
    scatter = 1.4826 * np.median(np.abs(flux[outside] - np.median(flux[outside])))
    error = 1.2533 * scatter * np.sqrt(1 / inside.sum() + 1 / outside.sum())
    return float(depth), float(error)


def _windows(time: np.ndarray, period: float, t0: float, duration: float):
    """Cycle number, in-transit and nearby out-of-transit masks."""
    epoch = np.round((time - t0) / period).astype(int)
    distance = np.abs(time - t0 - epoch * period)
    return epoch, distance < 0.4 * duration, (distance > duration) & (distance < 3 * duration)


def odd_even(time, flux, period: float, t0: float, duration: float) -> dict:
    """Depths of odd and even transits; a difference suggests a binary at 2P."""
    good = np.isfinite(flux)
    time, flux = np.asarray(time)[good], np.asarray(flux)[good]
    epoch, inside, outside = _windows(time, period, t0, duration)
    (odd, odd_err), (even, even_err) = (
        _depth(flux, inside & (epoch % 2 == p), outside & (epoch % 2 == p)) for p in (1, 0)
    )
    sigma = abs(odd - even) / np.hypot(odd_err, even_err)
    return {"depth_odd": odd, "depth_even": even, "odd_even_sigma": float(sigma)}


def secondary_depth(time, flux, period: float, t0: float, duration: float) -> dict:
    """Depth at phase 0.5; assumes a near-circular orbit."""
    good = np.isfinite(flux)
    time, flux = np.asarray(time)[good], np.asarray(flux)[good]
    _, inside, outside = _windows(time, period, t0 + period / 2, duration)
    depth, error = _depth(flux, inside, outside)
    return {"secondary_depth": depth, "secondary_sigma": float(depth / error)}


def centroid_offset(
    cube: np.ndarray, in_transit: np.ndarray, out_transit: np.ndarray, target
) -> float:
    """Distance in pixels from ``target`` (x, y) to the difference-image centroid."""
    if not in_transit.any() or not out_transit.any():
        return np.nan
    diff = np.nanmedian(cube[out_transit], axis=0) - np.nanmedian(cube[in_transit], axis=0)
    yy, xx = np.mgrid[0 : diff.shape[0], 0 : diff.shape[1]]
    near = np.hypot(xx - target[0], yy - target[1]) <= CENTROID_RADIUS
    masked = np.where(near, np.nan_to_num(diff), 0.0)
    peak = masked.max()
    if peak <= 0:
        return np.nan
    weights = np.where(masked >= 0.5 * peak, masked, 0.0)
    x = (weights * xx).sum() / weights.sum()
    y = (weights * yy).sum() / weights.sum()
    return float(np.hypot(x - target[0], y - target[1]))


def blend_failures(checks) -> set[str]:
    """Signals whose centroid is over one pixel away or with a secondary eclipse.

    Odd/even is excluded: its white-noise errors flag confirmed planets.
    """
    bad = (checks.centroid_offset_arcsec > MAX_OFFSET_ARCSEC) | (
        checks.secondary_sigma > MAX_SECONDARY_SIGMA
    )
    return set(checks[bad].planet_id)


def trial_account(
    n_planet_tests: int, n_visit_tests: int, planet_rate: float, visit_rate: float, alpha: float
) -> dict:
    """Every timing test performed, and what chance alone is expected to pass."""
    trials = n_planet_tests + n_visit_tests
    return {
        "n_planet_tests": n_planet_tests,
        "n_visit_tests": n_visit_tests,
        "n_trials": trials,
        "planet_route_false_alarm_rate": planet_rate,
        "visit_route_false_alarm_rate": visit_rate,
        "expected_false_alarms_empirical": n_planet_tests * planet_rate
        + n_visit_tests * visit_rate,
        "bonferroni_alpha": alpha / trials,
    }
