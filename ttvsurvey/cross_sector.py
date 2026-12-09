"""Offline search for long-period sinusoidal timing variations and quadratic drift.

Run with scripts/limits.sh N .venv-null/bin/python -m ttvsurvey.cross_sector --workers N.
"""

from __future__ import annotations

import argparse
import hashlib
import os
from concurrent.futures import ProcessPoolExecutor

import h5py
import numpy as np
import pandas as pd
from numba import njit

from ttvsurvey import sector_gp as sg
from ttvsurvey import sector_gp_ext as ext
from ttvsurvey import sector_gp_null as sgn
from ttvsurvey.config import BTJD_OFFSET, MINUTES_PER_DAY

MIN_BASELINE = 60.0
MIN_VISITS = 6
N_NULL = 63
N_SIGNAL = 8
SNR_MIN = 3.0


def plan(original, extension, catalog):
    runs = pd.concat([original.assign(bank="original"), extension.assign(bank="extension")])
    if runs.duplicated(["tic_id", "sector"]).any():
        raise ValueError("Overlapping star-sectors in input surveys")
    catalog = catalog.dropna(subset=["t0_bjd", "period", "duration_h"])
    catalog = catalog.drop_duplicates(["tic_id", "planet_id", "period", "t0_bjd", "duration_h"])
    if catalog.duplicated(["tic_id", "planet_id"]).any():
        raise ValueError("Conflicting catalog ephemerides for the same signal")
    catalog_groups = dict(tuple(catalog.groupby("tic_id")))
    for tic, group in runs.groupby("tic_id", sort=True):
        if len(group) < 2:
            continue
        seeds = []
        for row in catalog_groups.get(tic, catalog.iloc[:0]).itertuples():
            seeds.append((row.planet_id, row.period, row.t0_bjd - BTJD_OFFSET, row.duration_h / 24))
        # Admit single-sector signals. For blind seeds keep distinct periods from
        # flagged sectors plus the strongest sector even when its timing test failed.
        good = group.dropna(subset=["SDE", "period", "T0", "duration"]).sort_values(
            ["SDE", "sector"], ascending=[False, True])
        good = good[good.SDE >= 7]
        for i, row in enumerate(good.itertuples()):
            if i and row.ttv_detected_raw != True and row.ttv_detected != True:
                continue
            # Deduplicate only when the seed's predicted conjunction also matches.
            same = False
            for _, period, t0, duration in seeds:
                cycle = np.rint((row.T0 - t0) / period)
                if abs(row.period / period - 1) < 0.006 and abs(row.T0 - t0 - cycle * period) < duration:
                    same = True
                    break
            if not same:
                seeds.append((f"blind-s{row.sector:03d}", row.period, row.T0, row.duration))
        if seeds:
            sectors = list(group[["sector", "bank"]].itertuples(index=False, name=None))
            yield str(tic), sectors, seeds


def read_sectors(tic, sectors):
    data = []
    for sector, bank in sectors:
        root = {"original": sg.RUNS, "extension": ext.RUNS, "comparison": sgn.TOI580_RUNS}[bank]
        path, = (root / f"TIC{tic}" / f"s{sector:03d}").glob("*_tls.h5")
        with h5py.File(path) as product:
            t = np.asarray(product["time_flat"], float)
            f = np.asarray(product["flux_flat"], float)
        ok = np.isfinite(t) & np.isfinite(f)
        if ok.sum() < 20:
            continue
        t, idx = np.unique(t[ok], return_index=True)
        f = f[ok][idx]
        med = np.median(f)
        if med > 0:
            data.append((sector, t, f / med - 1))
    return data


def profiles(data, period, t0, duration):
    """Fold short groups of orbital cycles within each sector, retaining cadence counts."""
    nb = int(np.clip(np.ceil(10 * period / duration), 48, 512))
    norbit = max(1, int(min(8, duration / 0.012) / period))
    visits, counts, sums = [], [], []
    for sector, t, flux in data:
        scatter = 1.4826 * np.median(np.abs(np.diff(flux) - np.median(np.diff(flux)))) / np.sqrt(2)
        if not scatter > 0:
            continue
        cycle = (t - t0) / period
        orbit = np.rint(cycle).astype(int)
        group = orbit // norbit
        edges = np.r_[0, np.flatnonzero(np.diff(group)) + 1, len(group)]
        phase = np.rint(cycle * nb).astype(int) % nb
        for lo, hi in zip(edges[:-1], edges[1:]):
            if hi - lo < 20:
                continue
            bins = phase[lo:hi]
            n = np.bincount(bins, minlength=nb)
            counts.append(n / scatter**2)
            sums.append(np.bincount(bins, weights=flux[lo:hi], minlength=nb) / scatter**2)
            visits.append((sector, np.mean(t[lo:hi])))
    return np.asarray(visits), np.asarray(counts), np.asarray(sums)


def template(phase, duty):
    distance = np.abs((phase + 0.5) % 1 - 0.5)
    return np.clip((0.5 - distance / duty) / 0.2, 0, 1)


class MatchedFilter:
    """Weighted local intercept and trapezoid fit at every visit and trial phase."""

    def __init__(self, weights, duty):
        self.weights = weights
        self.phase = np.arange(weights.shape[1]) / weights.shape[1]
        h = template(self.phase, duty)
        window = abs((self.phase + 0.5) % 1 - 0.5) <= 1.5 * duty
        self.h = np.fft.rfft(h)
        self.window = np.fft.rfft(window)
        w = np.fft.rfft(weights)
        total = self.convolve(w, self.window)
        wh = self.convolve(w, self.h)
        self.mean_h = wh / np.maximum(total, 1e-20)
        info = self.convolve(w, np.fft.rfft(h*h)) - wh * self.mean_h
        # Reject empty transit/baseline support and roundoff in empty bins.
        valid = (info > 1e-6 * weights.max(axis=1, keepdims=True)) & (self.mean_h < 0.85)
        self.norm = np.sqrt(np.where(valid, info, np.inf))

    def convolve(self, spectrum, kernel):
        return np.fft.irfft(spectrum * kernel, n=len(self.phase))

    def scores(self, weighted_flux):
        y = np.fft.rfft(weighted_flux)
        return (self.mean_h * self.convolve(y, self.window) - self.convolve(y, self.h)) / self.norm


@njit(cache=True)
def best_linear_grid(z, cycles, slopes, offsets, anchor):
    """Find the best coherent folded depth, using the same grid for data and injections."""
    best = -np.inf
    chosen_slope = 0.
    chosen_offset = 0
    nb = z.shape[1]
    for slope in slopes:
        centers = np.rint((cycles * slope + anchor) * nb).astype(np.int64)
        for offset in offsets:
            score = 0.
            for v in range(z.shape[0]):
                score += z[v, (centers[v] + offset) % nb]
            if score > best:
                best = score
                chosen_slope = slope
                chosen_offset = offset
    return chosen_slope, anchor + chosen_offset / nb


def linear_seed(z, cycles, slopes, offsets, anchor=0.):
    slope, offset = best_linear_grid(np.clip(z, -8, 8), cycles, slopes, offsets, anchor)
    return cycles * slope + offset, slope, offset


def timings(z, norm, phase, duty, period):
    """Measure a visit offset and curvature error in days relative to the refined seed."""
    nb = z.shape[1]
    half = max(2, int(np.ceil(duty * nb)))
    center = np.rint(phase * nb).astype(int)
    offsets = np.arange(-half, half + 1)
    idx = (center[:, None] + offsets) % nb
    rows = np.arange(len(z))
    k = np.argmax(z[rows[:, None], idx], axis=1)
    peak = idx[rows, k]
    top = z[rows, peak]
    left, right = z[rows, (peak-1) % nb], z[rows, (peak+1) % nb]
    curvature = 2*top - right - left
    valid = ((k > 0) & (k < len(offsets)-1) & (top >= SNR_MIN) & (curvature > 0)
             & np.isfinite(norm[rows, peak]))
    delta = (right-left) / (2*np.maximum(curvature, 1e-12))
    shift = ((center + offsets[k] + delta) / nb - phase) * period
    err = period / nb * np.sqrt(1/12 + 1 / np.maximum(top * curvature, 1e-12))
    return valid, shift, err, top / norm[rows, peak]


def scan(visits, valid, shift, error):
    """Profile a weighted linear ephemeris in every alternative, then take the best improvement."""
    sectors, t = visits[valid].T
    if len(t) < MIN_VISITS or len(np.unique(sectors)) < 2 or np.ptp(t) < MIN_BASELINE:
        return None
    baseline = np.ptp(t)
    x = (t - np.mean(t)) / baseline
    w = 1 / error[valid]
    q, _ = np.linalg.qr(np.column_stack((w, w*x)))
    y = shift[valid] * w
    y -= q @ (q.T @ y)
    drift = w*x*x
    drift -= q @ (q.T @ drift)
    drift_score = (drift @ y)**2 / (drift @ drift)
    # Four frequency samples per independent Fourier spacing.
    frequencies = np.arange(1, baseline / MIN_BASELINE + 1e-10, 0.25)
    angle = 2*np.pi*x[:, None]*frequencies
    s, c = np.sin(angle)*w[:, None], np.cos(angle)*w[:, None]
    s -= q @ (q.T @ s)
    c -= q @ (q.T @ c)
    ss, cc, sc = (s*s).sum(axis=0), (c*c).sum(axis=0), (s*c).sum(axis=0)
    sy, cy = y @ s, y @ c
    det = ss*cc - sc*sc
    ok = det > 1e-8 * ss*cc
    scores = np.full(len(frequencies), -np.inf)
    scores[ok] = (cc[ok]*sy[ok]**2 + ss[ok]*cy[ok]**2 - 2*sc[ok]*sy[ok]*cy[ok]) / det[ok]
    best = np.argmax(scores)
    if scores[best] > drift_score:
        return float(scores[best]), "sinusoid", baseline / frequencies[best]
    return float(drift_score), "quadratic", np.nan


def search(data, seed, rng, n_null=N_NULL, n_signal=N_SIGNAL, visit_rows=None):
    label, period, t0, duration = seed
    if not (period > 0 and 0 < duration / period < 0.15):
        return {"status": "unsupported_duty"}
    duty = duration / period
    visits, n, y = profiles(data, period, t0, duration)
    baseline = np.ptp(visits[:, 1]) if len(visits) else np.nan
    if len(visits) < MIN_VISITS or baseline < MIN_BASELINE:
        return {"status": "short_baseline_or_few_visits", "n_visits": len(visits),
                "baseline_days": baseline}
    filt = MatchedFilter(n, duty)
    z = filt.scores(y)
    t = visits[:, 1]
    nb = z.shape[1]
    offsets = np.arange(-int(np.ceil(duty * nb)), int(np.ceil(duty * nb)) + 1)
    n_slope = max(1, int(np.ceil(0.006 * np.ptp(t) / (duration / 4))))
    slopes = (np.linspace(-0.006, 0.006, 2*n_slope + 1) if label.startswith("blind-")
              else np.array([0.]))
    cycles = (t - t0) / period
    phase, slope, offset = linear_seed(z, cycles, slopes, offsets)
    valid, shift, error, depth_at_peak = timings(z, filt.norm, phase, duty, period)
    if visit_rows is not None:
        visit_rows.extend({"sector": int(sector), "visit_btjd": time, "offset_min": oc * MINUTES_PER_DAY,
                           "err_min": err * MINUTES_PER_DAY, "fitted_depth": dep}
                          for (sector, time), oc, err, dep in
                          zip(visits[valid], shift[valid], error[valid], depth_at_peak[valid]))
    obs = scan(visits, valid, shift, error)
    out = {"status": "insufficient_timings", "n_visits": len(t), "n_timed": int(valid.sum()),
           "n_timed_sectors": len(np.unique(visits[valid, 0])), "baseline_days": np.ptp(t),
           "refined_period": period / (1-slope), "refined_t0_btjd": t0 + offset*period / (1-slope),
           "phase_offset": offset}
    if obs is None:
        return out
    # Use a single fitted depth for both constant and variable injected trains.
    # Estimate it at the predicted centers in ALL visits to avoid a peak-S/N selection bias.
    col = np.rint(phase * len(filt.phase)).astype(int) % len(filt.phase)
    row = np.arange(len(t))
    norm = filt.norm[row, col]
    ok = np.isfinite(norm)
    if not ok.any():
        return {**out, "status": "no_depth"}
    depth = np.sum(z[row[ok], col[ok]] * norm[ok]) / np.sum(norm[ok]**2)
    out.update(score=obs[0], model=obs[1], super_period_days=obs[2], injection_depth=depth)
    if not depth > 0:
        return {**out, "status": "no_depth"}
    # Off-phase injections retain the native folded cadence weights, gaps and stellar
    # backgrounds. Keep the injected search window away from the observed transit.
    margin = 3.1*duty
    null_scores, bad = [], 0
    recovered = {"sinusoid": 0, "quadratic": 0}
    signal_trials = []
    for i in range(n_null + 2*n_signal):
        anchor = rng.uniform(margin, 1-margin)
        trial = phase + anchor
        model = "constant" if i < n_null else ("sinusoid" if i < n_null+n_signal else "quadratic")
        if model == "sinusoid":
            perturb = 20 / MINUTES_PER_DAY * np.sin(2*np.pi*t/min(180, np.ptp(t)) + rng.uniform(0, 2*np.pi))
        elif model == "quadratic":
            perturb = rng.choice([-1, 1]) * 20 / MINUTES_PER_DAY * ((t-t.mean()) / (np.ptp(t)/2))**2
        else:
            perturb = 0.
        shape = template(filt.phase - (trial + perturb/period)[:, None], duty)
        simulated = filt.scores(y - n * depth * shape)
        refit, _, _ = linear_seed(simulated, cycles, slopes, offsets, anchor)
        iv, iy, ie, _ = timings(simulated, filt.norm, refit, duty, period)
        fit = scan(visits, iv, iy, ie)
        if model == "constant":
            if fit is None:
                bad += 1
            else:
                null_scores.append(fit[0])
        else:
            signal_trials.append((model, fit))
    null_scores = np.asarray(null_scores)

    def empirical(score):
        # Conservatively count unusable nulls as exceedances.
        return (1 + bad + np.count_nonzero(null_scores >= score)) / (n_null+1)

    for model, fit in signal_trials:
        if fit is not None and fit[1] == model and empirical(fit[0]) <= 0.05:
            recovered[model] += 1
    return {**out, "status": "tested", "n_null": n_null, "usable_nulls": len(null_scores),
            "empirical_fap": empirical(obs[0]), "n_injected_each": n_signal,
            "recovered_sine": recovered["sinusoid"], "recovered_drift": recovered["quadratic"]}


def run_host(job):
    tic, sectors, seeds = job
    data = read_sectors(tic, sectors)
    rows = []
    measurements = []
    for seed in seeds:
        label, period, t0, duration = seed
        key = hashlib.sha256(f"{tic}:{label}".encode()).digest()[:8]
        rng = np.random.default_rng(int.from_bytes(key, "little"))
        visits = []
        result = search(data, seed, rng, visit_rows=visits)
        measurements.extend({"tic_id": tic, "seed": label, **v} for v in visits)
        rows.append({"tic_id": tic, "seed": label, "n_cached_sectors": len(data),
                     "period": period, "t0_btjd": t0, "duration": duration, **result})
    return rows, measurements


def comparison():
    sectors = pd.read_csv(sg.OUT / "null_toi580.csv").sector
    seed = ("TOI-580.01", sgn.TOI580_PERIOD, sgn.TOI580_T0_BJD - BTJD_OFFSET,
            sgn.TOI580_DURATION_H / 24)
    return run_host((sgn.TOI580_TIC, [(s, "comparison") for s in sectors], [seed]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if not 1 <= args.workers <= min(30, len(os.sched_getaffinity(0))):
        parser.error("workers must fit the CPU affinity and the 30-CPU ceiling")

    def read(path):
        return pd.read_csv(path, dtype={"tic_id": str})

    jobs = list(plan(read(sg.OUT / "runs.csv"), read(ext.OUT / "runs.csv"),
                     read(sg.OUT.parent / "inventory_young.csv")))
    print(f"Processing {len(jobs)} hosts, {sum(len(j[2]) for j in jobs)} seeds", flush=True)
    rows, visits = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, (batch, measurements) in enumerate(pool.map(run_host, jobs), 1):
            rows.extend(batch)
            visits.extend(measurements)
            if i % 100 == 0:
                print(f"{i}/{len(jobs)} hosts", flush=True)
    targeted, measurements = comparison()
    table = pd.DataFrame(rows)
    table["family_fap"] = (table.empirical_fap * len(table)).clip(upper=1)
    table.to_csv(sg.OUT / "cross_sector.csv", index=False)
    pd.DataFrame(targeted).to_csv(sg.OUT / "cross_sector_toi580.csv", index=False)
    pd.DataFrame(visits + measurements).to_csv(sg.OUT / "cross_sector_visits.csv", index=False)
    print(table.status.value_counts(), flush=True)


if __name__ == "__main__":
    main()
