"""Refit the individual-screen survivors on cached raw sector photometry.

Run with scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.sector_robustness.
"""

from __future__ import annotations

from dataclasses import replace
from itertools import product

import numpy as np
import pandas as pd
from quicklook import h5io
from quicklook.ttv import ttv_statistics
from scipy.linalg import solveh_banded
from wotan import flatten

from ttvsurvey import sector_gp as sg
from ttvsurvey import sector_gp_null as sgn
from ttvsurvey.config import MINUTES_PER_DAY, SETTINGS
from ttvsurvey.lightcurves import transit_mask
from ttvsurvey.sector_gp_vet import AGREE_R
from ttvsurvey.timing import Ephem, time_planet

METHODS = ("biweight", "gp", "polynomial")
SCALES = (1.0, 1.7, 2.5)


def gp_trend(t, flux, error, use, window):
    """Posterior mean of an exponential-kernel GP on an irregular cadence grid."""
    center = np.median(flux[use])
    scatter = 1.4826 * np.median(np.abs(flux[use] - center))
    amplitude = max(scatter, np.median(error[use]))
    # The OU prior has a tridiagonal precision matrix. Masked points add no data.
    dt = np.diff(t) / window
    rho = np.exp(-dt)
    precision = 1 / (amplitude**2 * -np.expm1(-2 * dt))
    weight = use.astype(float) / error**2
    bands = np.zeros((2, len(t)))
    bands[0] = weight
    bands[0, 0] += 1 / amplitude**2
    bands[0, :-1] += rho**2 * precision
    bands[0, 1:] += precision
    bands[1, :-1] = -rho * precision
    return center + solveh_banded(bands, weight * (flux - center), lower=True)


def polynomial_trend(t, f, window):
    """Local quadratic baseline sampled at out-of-transit knots."""
    knots = np.unique(np.r_[0, np.searchsorted(t, np.arange(t[0], t[-1], window / 16)),
                            len(t) - 1, np.flatnonzero(np.diff(t) > window / 8),
                            np.flatnonzero(np.diff(t) > window / 8) + 1])
    values = np.full(len(knots), np.nan)
    for i, center in enumerate(t[knots]):
        left, right = np.searchsorted(t, [center - window / 2, center + window / 2])
        if right - left >= 5:
            x = (t[left:right] - center) / window
            values[i] = np.polynomial.polynomial.polyfit(x, f[left:right], 2)[0]
    valid = np.isfinite(values)
    if valid.sum() < 2:
        return np.full_like(t, np.nan)
    return np.interp(t, t[knots][valid], values[valid], left=np.nan, right=np.nan)


def flattened(time, flux, error, ephem, method, window):
    masked = transit_mask(time, [ephem])
    flat = np.full(time.shape, np.nan)
    for idx in np.split(np.arange(len(time)), np.flatnonzero(np.diff(time) > 0.5) + 1):
        use = ~masked[idx]
        if use.sum() < 5:
            continue
        t, f = time[idx], flux[idx]
        if method == "gp":
            trend = gp_trend(t, f, error[idx], use, window)
        else:
            train = t[use]
            if method == "biweight":
                _, baseline = flatten(train, f[use], method="biweight", window_length=window,
                                      break_tolerance=0.5, edge_cutoff=0, return_trend=True)
            else:
                baseline = polynomial_trend(train, f[use], window)
            good = np.isfinite(baseline)
            if good.sum() < 2:
                continue
            trend = np.interp(t, train[good], baseline[good], left=np.nan, right=np.nan)
        valid = (t >= t[use][0]) & (t <= t[use][-1]) & (trend > 0)
        flat[idx[valid]] = f[valid] / trend[valid]
    return flat


def analyse(data):
    ephem = Ephem(float(data["period"]), float(data["T0"]), float(data["duration"]))
    t, f, err = (np.asarray(data[k], float) for k in ("time_raw", "flux_raw", "err_raw"))
    valid = np.isfinite(t) & np.isfinite(f) & np.isfinite(err) & (err > 0)
    t, unique = np.unique(t[valid], return_index=True)
    f, err = f[valid][unique], err[valid][unique]
    base = max(SETTINGS.flatten_window_min_days, SETTINGS.flatten_window_durations * ephem.duration)
    fits, epochs = [], []
    reference = pd.Series(np.asarray(data["ttv_tcs"], float),
                          index=np.rint((np.asarray(data["ttv_tcs"]) - ephem.t0) / ephem.period).astype(int))
    by_epoch = {}
    for method, scale in product(METHODS, SCALES):
        flat = flattened(t, f, err, ephem, method, base * scale)
        timing = time_planet(t, flat, ephem)
        fits.append({"method": method, "scale": scale, "window_days": base * scale,
                     **timing.summary})
        for tt in timing.times:
            by_epoch.setdefault(tt.epoch, []).append(tt)
            epochs.append({"epoch": tt.epoch, "method": method, "scale": scale,
                           "tc_btjd": tt.tc, "err_days": tt.tc_err})

    consensus, spreads = [], []
    for epoch, times in sorted(by_epoch.items()):
        if len(times) != len(fits) or epoch not in reference.index:
            continue
        tc = np.array([tt.tc for tt in times])
        spread = np.std(tc, ddof=1)
        spreads.append(spread * MINUTES_PER_DAY)
        error = np.hypot(np.median([tt.tc_err for tt in times]), spread)
        consensus.append(replace(times[0], tc=np.median(tc), tc_err=error))
    stats = ttv_statistics(consensus)
    corr = np.nan
    if len(consensus) >= 4:
        e = np.array([tt.epoch for tt in consensus])
        ref = reference.loc[e].to_numpy()
        weights = 1 / np.array([tt.tc_err for tt in consensus])
        ref_oc = ref - np.polyval(np.polyfit(e, ref, 1, w=weights), e)
        if np.std(ref_oc) and np.std(stats.oc):
            corr = np.corrcoef(stats.oc, ref_oc)[0, 1]
    count = sum(bool(row["ttv_detected_raw"]) for row in fits)
    summary = {"fits_detected": count, "fits_total": len(fits), "shared_epochs": len(consensus),
               "median_systematic_min": np.median(spreads) if spreads else np.nan,
               "ref_oc_r": corr, "combined_p": stats.pvalue,
               "combined_robust_p": stats.pvalue_robust,
               "persists": bool(count == len(fits) and stats.detected and corr >= AGREE_R)}
    return fits, epochs, summary


def main():
    sgn.check_null_revision()
    selected = pd.read_csv(sg.OUT / "empirical_vetted.csv", dtype={"tic_id": str})
    tables = {"fits": [], "epochs": [], "summary": []}
    for row in selected[selected.screen == "passes_screen"].itertuples():
        root = sgn.RUNS if row.tier != 4 else sg.ROOT / "runs" / "sector_gp_ext"
        folder = root / f"TIC{row.tic_id}" / f"s{row.sector:03d}"
        path, = folder.glob("*_tls.h5")
        fits, epochs, summary = analyse(h5io.load(str(path)))
        key = {"tic_id": row.tic_id, "sector": row.sector}
        for name, records in (("fits", fits), ("epochs", epochs), ("summary", [summary])):
            tables[name].extend({**key, **r} for r in records)
        print(row.tic_id, row.sector, summary, flush=True)
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(sg.OUT / f"robustness_{name}.csv", index=False)


if __name__ == "__main__":
    main()
