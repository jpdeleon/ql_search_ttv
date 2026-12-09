"""Injection-recovery of TTVs through the survey's blind per-sector search.

Synthetic transits, with and without sinusoidal TTVs, are multiplied into quiet
young-star light curves (tier-3 star-sectors where nothing was found) and run
through the same ``ql run`` command as the survey, plus ``--ttv-null``.

    .venv/bin/python -m ttvsurvey.ttv_recovery plan
    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.ttv_recovery run --pilot
    scripts/limits.sh 28 .venv/bin/python -m ttvsurvey.ttv_recovery run
    .venv/bin/python -m ttvsurvey.ttv_recovery collect
"""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import os
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from ttvsurvey import sector_gp as sg
from ttvsurvey import sector_gp_null as sgn
from ttvsurvey.config import MINUTES_PER_DAY, RESULTS_DIR, ROOT
from ttvsurvey.downloads import MAX_REQUESTS
from ttvsurvey.injection import InjectionSpec, injected_times

LOG = logging.getLogger(__name__)
PYTHON = ROOT / ".venv-null" / "bin" / "python"
RUNS = ROOT / "runs" / "ttv_recovery"
OUT = RESULTS_DIR / "ttv_recovery"

SEED = 20261208
N_STARS = 21  # split evenly over three variability bins
N_CANDIDATES = 450  # quiet star-sectors whose light curves are measured
# Per transit, from the point-to-point scatter. The pilot measured at most ~0.7 of this
# in the timing fit, which needs 10 for a detection.
SNR_LEVELS = (15.0, 30.0, 60.0)
AMPLITUDES_MIN = (10.0, 30.0, 60.0)  # TTV semi-amplitude
SUPER_PERIODS = (10.0, 40.0)  # days; a sector spans about 27
N_CONSTANT = 2  # constant-period draws per star and S/N
PERIOD_RANGE = (1.0, 6.0)  # days, log-uniform
PERIOD_TOLERANCE = 0.01
SMOOTH_DAYS = 0.1  # bin width for the variability measure


def star_metrics(data: dict) -> dict:
    """Variability, point-to-point noise, cadence and start of one saved light curve."""
    time = np.asarray(data["time_raw"], float)
    flux = np.asarray(data["flux_raw"], float)
    good = np.isfinite(time) & np.isfinite(flux)
    time, flux = time[good], flux[good] / np.median(flux[good])
    diff = np.diff(flux)
    noise = 1.4826 * np.median(np.abs(diff - np.median(diff))) / np.sqrt(2)
    bins = pd.Series(flux).groupby(np.floor(time / SMOOTH_DAYS)).median()
    low, high = np.percentile(bins, [5, 95])
    return {"noise": float(noise), "variability_ppt": float(1e3 * (high - low)),
            "cadence": float(np.median(np.diff(time))), "start": float(time[0])}


def quiet_candidates(runs: pd.DataFrame) -> pd.DataFrame:
    """One random sector per tier-3 star in which the survey found nothing."""
    quiet = runs[(runs.tier == 3) & (runs.SDE < 7) & ~runs.ttv_detected_raw.astype(bool)]
    one = quiet.sample(frac=1, random_state=SEED).drop_duplicates("tic_id")
    return one.head(N_CANDIDATES).reset_index(drop=True)


def select_hosts(measured: pd.DataFrame, n_stars: int = N_STARS) -> pd.DataFrame:
    """Equal numbers of stars from each third of the variability distribution."""
    bins = pd.qcut(measured.variability_ppt, 3, labels=False)
    tagged = measured.assign(variability_bin=bins)
    picked = [group.sample(n_stars // 3, random_state=SEED)
              for _, group in tagged.groupby("variability_bin")]
    return pd.concat(picked).reset_index(drop=True)


def duration_for(period: float) -> float:
    return 0.12 * (period / 6.0) ** (1 / 3)  # days, as in step_injection


def depth_for_snr(snr: float, noise: float, duration: float, cadence: float) -> float:
    return float(snr * noise / np.sqrt(duration / cadence))


def _cells() -> list[tuple[float, float, int]]:
    """(amplitude, super-period, draw); amplitude 0 marks a constant period."""
    constant = [(0.0, SUPER_PERIODS[0], draw) for draw in range(N_CONSTANT)]
    return constant + [(a, s, 0) for a, s in itertools.product(AMPLITUDES_MIN, SUPER_PERIODS)]


def trials(hosts: pd.DataFrame) -> pd.DataFrame:
    """Every injection of the grid, in a fixed order with fixed random draws."""
    rng = np.random.default_rng(SEED)
    rows = []
    for host, snr, (amplitude, super_period, draw) in itertools.product(
            hosts.to_dict("records"), SNR_LEVELS, _cells()):
        period = float(np.exp(rng.uniform(*np.log(PERIOD_RANGE))))
        duration = duration_for(period)
        rows.append({
            **host,
            "trial_id": f"{host['tic_id']}_s{int(host['sector']):03d}_snr{snr:.0f}"
                        f"_a{amplitude:.0f}_sp{super_period:.0f}_{draw}",
            "snr_target": snr, "amplitude_min": amplitude, "super_period": super_period,
            "draw": draw, "period": period, "duration": duration,
            "t0": float(host["start"] + rng.uniform(0, period)),
            "depth": depth_for_snr(snr, host["noise"], duration, host["cadence"]),
            "phase": float(rng.uniform(0, 2 * np.pi)),
        })
    return pd.DataFrame(rows)


def pilot_subset(grid: pd.DataFrame) -> pd.DataFrame:
    """One star per variability bin, every S/N, one constant and one variable signal."""
    stars = grid.drop_duplicates("variability_bin").tic_id
    constant = (grid.amplitude_min == 0) & (grid.draw == 0)
    variable = (grid.amplitude_min == 30) & (grid.super_period == SUPER_PERIODS[0])
    return grid[grid.tic_id.isin(stars) & (constant | variable)].reset_index(drop=True)


def spec_from(trial: dict) -> InjectionSpec:
    return InjectionSpec(
        period=float(trial["period"]), t0=float(trial["t0"]), duration=float(trial["duration"]),
        depth=float(trial["depth"]), amplitude=float(trial["amplitude_min"]) / MINUTES_PER_DAY,
        super_period=float(trial["super_period"]), phase=float(trial["phase"]),
    )


def command(trial: dict, folder: Path, python: Path = PYTHON) -> list[str]:
    ql = sgn.command(str(trial["tic_id"]), int(trial["sector"]), folder)
    return [str(python), "-m", "ttvsurvey.ql_inject", str(folder / "spec.json"), *ql[1:]]


def _finished(status: Path, retry: tuple) -> set:
    if not status.exists():
        return set()
    last = {r["trial_id"]: r["status"] for r in map(json.loads, status.read_text().splitlines())}
    return {trial for trial, state in last.items() if state not in ("rate_limited", *retry)}


def _same_injection(trial: dict, runs: Path) -> bool:
    """The saved output belongs to this injection, not an earlier grid's."""
    spec = runs / trial["trial_id"] / "spec.json"
    return spec.exists() and json.loads(spec.read_text()) == spec_from(trial).__dict__


def _run_one(trial: dict, runs: Path, runner) -> str:
    folder = runs / trial["trial_id"]
    folder.mkdir(parents=True, exist_ok=True)
    for old in (*folder.glob("*_tls.h5"), *folder.glob("*.png")):
        old.unlink()  # ql refuses to start over an earlier attempt's figures
    (folder / "spec.json").write_text(json.dumps(spec_from(trial).__dict__))
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(ROOT)}
    try:
        done = runner(command(trial, folder), capture_output=True, text=True,
                      timeout=sgn.TIMEOUT_S, env=env)
    except subprocess.TimeoutExpired:
        return "timeout"
    except OSError as error:
        LOG.warning("%s: %s", trial["trial_id"], error)
        return "failed"
    log = done.stdout + done.stderr
    (folder / "ql.log").write_text(log)
    return sg.classify(done.returncode, log, sorted(folder.glob("*_tls.h5")))


def run(grid: pd.DataFrame, runs: Path = RUNS, runner=subprocess.run, retry: tuple = ()) -> None:
    """Run the unfinished trials, at most ``MAX_REQUESTS`` at once; stop if rate limited."""
    runs.mkdir(parents=True, exist_ok=True)
    status = runs / "status.jsonl"
    finished = _finished(status, retry)
    todo = [t for t in grid.to_dict("records")
            if t["trial_id"] not in finished or not _same_injection(t, runs)]
    LOG.info("%d trials to run, %d done", len(todo), len(grid) - len(todo))
    lock, limited = threading.Lock(), threading.Event()

    def one(trial):
        if limited.is_set():
            return
        state = _run_one(trial, runs, runner)
        if state == "rate_limited":
            limited.set()
        with lock, status.open("a") as handle:
            handle.write(json.dumps({"trial_id": trial["trial_id"], "status": state}) + "\n")
        LOG.info("%s %s", trial["trial_id"], state)

    with ThreadPoolExecutor(max_workers=MAX_REQUESTS) as pool:
        list(pool.map(one, todo))


def score(trial: dict, data: dict, time: np.ndarray) -> dict:
    """Was the injected signal found, and how well do its measured times match?"""
    spec = spec_from(trial)
    period, t0 = float(data.get("period", np.nan)), float(data.get("T0", np.nan))
    offset = (t0 - spec.t0 + spec.period / 2) % spec.period - spec.period / 2
    found = bool(abs(period / spec.period - 1) < PERIOD_TOLERANCE
                 and abs(offset) < spec.duration + spec.amplitude)
    out = {"found": found, "n_matched": 0, "pull_rms": np.nan, "err_median_min": np.nan}
    tcs = np.atleast_1d(np.asarray(data.get("ttv_tcs", []), float))
    if not found or tcs.size == 0:
        return out
    errs = np.atleast_1d(np.asarray(data["ttv_tc_errs"], float))
    truth = injected_times(time, spec)
    delta = tcs - truth[np.argmin(np.abs(tcs[:, None] - truth[None, :]), axis=1)]
    match = np.abs(delta) < spec.duration
    if not match.any():
        return out
    out.update(n_matched=int(match.sum()),
               pull_rms=float(np.sqrt(np.mean((delta[match] / errs[match]) ** 2))),
               err_median_min=float(np.median(errs[match]) * MINUTES_PER_DAY))
    return out


def _collect_one(trial: dict, runs: Path) -> dict | None:
    from quicklook import h5io

    from ttvsurvey.sector_gp_vet import empirical_verdict, method_agreement

    saved = sorted((runs / trial["trial_id"]).glob("*_tls.h5"))
    if not saved or not _same_injection(trial, runs):
        return None
    path = saved[-1]
    data = h5io.load(str(path))
    row = sg.read_h5(path)
    kept = {k: row[k] for k in (
        "SDE", "ttv_detected", "ttv_detected_raw", "ttv_pvalue_robust", "ttv_amplitude",
        "n_ttv_transits", "ttv_snr_median", "ttv_rotation_alias", "ttv_low_snr",
        "ttv_null_ran", "ttv_null_fap", "ttv_null_injection_reaches", "ttv_null_control_fires",
        "ttv_oc_slope_p", "ttv_oc_rotation_p", "ttv_null_control_statistics")}
    null = sgn.null_verdict(row) if row["ttv_null_ran"] is True else "no_raw_detection"
    agree = method_agreement(str(path))
    return {**trial, **score(trial, data, np.asarray(data["time_raw"], float)), **kept,
            "period_found": row["period"], "null_verdict": null,
            "agree_r": agree["agree_r"], "diff_chi2": agree["diff_chi2"],
            "empirical_screen": empirical_verdict({**row, **agree})}


def collect(grid: pd.DataFrame, runs: Path = RUNS) -> pd.DataFrame:
    rows = [r for r in (_collect_one(t, runs) for t in grid.to_dict("records")) if r]
    return pd.DataFrame(rows)


def sensitivity(trials: pd.DataFrame, hosts: pd.DataFrame) -> pd.DataFrame:
    """Report individual-screen recovery by measured host and injected signal properties."""
    table = trials.merge(hosts[["tic_id", "sector", "Prot_ls"]], on=["tic_id", "sector"],
                         how="left", validate="many_to_one")
    table["depth_over_noise"] = table.depth / table.noise
    table["variable"] = table.amplitude_min > 0
    table["recovered"] = (table.found & (table.SDE >= 7)
                          & (table.empirical_screen == "passes_screen"))
    rows = []
    for column in ("depth_over_noise", "variability_ppt", "Prot_ls"):
        # Include unknown rotation periods as their own bin.
        values = table[column].where(table[column] > 0)
        bins = pd.qcut(values, q=3, duplicates="drop")
        for (variable, interval), group in table.groupby(
                ["variable", bins.astype(str)], sort=True):
            rows.append({"variable": variable, "property": column, "bin": interval,
                         "hosts": group.tic_id.nunique(), "trials": len(group),
                         "recovered": int(group.recovered.sum())})
    return pd.DataFrame(rows)


def plan() -> pd.DataFrame:
    """Measure the quiet candidates, pick the hosts and write the grid."""
    from quicklook import h5io

    runs = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
    candidates = quiet_candidates(runs)
    measured = pd.DataFrame([
        {"tic_id": r.tic_id, "sector": r.sector, "tmag": r.tmag, "age_myr": r.age_myr,
         **star_metrics(h5io.load(r.path))}
        for r in candidates.itertuples()
    ])
    grid = trials(select_hosts(measured))
    OUT.mkdir(parents=True, exist_ok=True)
    grid.to_csv(OUT / "grid.csv", index=False)
    return grid


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "run", "collect"))
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if args.action == "plan":
        LOG.info("%d trials planned", len(plan()))
        return
    grid = pd.read_csv(OUT / "grid.csv", dtype={"tic_id": str})
    if args.pilot:
        grid = pilot_subset(grid)
    if args.action == "run":
        sgn.check_null_revision()
        run(grid, retry=("failed", "timeout", "mast_timeout") if args.retry_failed else ())
        return
    name = "pilot.csv" if args.pilot else "trials.csv"
    table = collect(grid)
    table.to_csv(OUT / name, index=False)
    if not args.pilot:
        hosts = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
        sensitivity(table, hosts).to_csv(OUT / "sensitivity.csv", index=False)
    LOG.info("%d of %d trials written to %s", len(table), len(grid), OUT / name)


if __name__ == "__main__":
    main()
