"""Measure modulation periods from archived timings of recovered injections."""
import json

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from ttvsurvey.config import RESULTS_DIR
from ttvsurvey.step_blind import SDE_MIN


def modulation_solutions(timings):
    """Fit a linear ephemeris and a free sinusoid without using injection parameters."""
    data = pd.DataFrame(timings, columns=["epoch", "tc_btjd", "tc_err_days"], dtype=float).dropna()
    data = data[np.isfinite(data).all(axis=1) & data.tc_err_days.gt(0)]
    # Four linear coefficients and one frequency require at least six timings
    # to leave a degree of freedom.
    if data.epoch.nunique() < 6:
        return []
    epoch = (data.epoch - data.epoch.mean()).to_numpy()
    time = ((data.tc_btjd - data.tc_btjd.mean()) * 1440).to_numpy()
    err = data.tc_err_days.to_numpy() * 1440
    line = np.column_stack((np.ones(len(epoch)), epoch))
    coeff = np.linalg.lstsq(line / err[:, None], time / err, rcond=None)[0]
    period = coeff[1] / 1440
    if period <= 0:
        return []
    days = epoch * period
    residual = time - line @ coeff
    linear_chi2 = np.sum((residual / err) ** 2)

    def fit(frequency):
        phase = 2 * np.pi * frequency * days
        design = np.column_stack((line, np.sin(phase), np.cos(phase)))
        beta, _, rank, _ = np.linalg.lstsq(design / err[:, None], residual / err, rcond=None)
        if rank < design.shape[1]:
            return np.inf, np.nan
        return np.sum(((residual - design @ beta) / err) ** 2), np.hypot(*beta[2:])

    baseline = np.ptp(days)
    low, high = 1 / baseline, 0.5 / period
    grid = np.linspace(low, high, int(np.ceil(30 * baseline * (high - low))) + 1)
    scores = np.array([fit(f)[0] for f in grid])
    candidates = [(scores[i], grid[i]) for i in (0, -1) if np.isfinite(scores[i])]
    for i in find_peaks(-scores)[0]:
        optimum = minimize_scalar(lambda f: fit(f)[0], bounds=(grid[i-1], grid[i+1]),
                                  method="bounded", options={"xatol": 1e-12})
        if optimum.success and np.isfinite(optimum.fun):
            candidates.append((optimum.fun, optimum.x))
    return [dict(rank=rank, n_timed=len(epoch), search_min_days=1/high, search_max_days=baseline,
                 period_days=1/frequency, semiamplitude_min=fit(frequency)[1], chi2=score,
                 linear_chi2=linear_chi2)
            for rank, (score, frequency) in enumerate(sorted(candidates)[:3], 1)]


def run():
    folder = RESULTS_DIR / "stitched_calibration"
    rows = []
    for path in sorted(folder.glob("TIC*/trial_*.json")):
        trial = json.loads(path.read_text())
        if (trial["status"] != "ok" or trial["amplitude_min"] <= 0 or not trial["vetted"]
                or trial["period_class"] != "P" or trial["timing_period_class"] != "P"
                or trial["sde"] < SDE_MIN):
            continue
        for solution in modulation_solutions(trial.get("timed_epochs", [])):
            rows.append(dict(tic_id=trial["tic_id"], trial_index=int(path.stem.split("_")[-1]),
                             **solution, input_modulation_days=trial["super_period"]))
    columns = ["tic_id", "trial_index", "rank", "n_timed", "search_min_days", "search_max_days",
               "period_days", "semiamplitude_min", "chi2", "linear_chi2", "input_modulation_days"]
    path = folder / "recovered_modulation_periods.csv"
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(rows, columns=columns).to_csv(tmp, index=False)
    tmp.replace(path)


if __name__ == "__main__":
    run()
