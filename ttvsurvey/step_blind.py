"""Step 6: run a blind period search on every injection used for timing.

Detrending uses no ephemeris mask and a fixed window, so nothing about the
injected signal reaches the search. This is a plain TLS run, not the full
Quicklook retry chain. Writes ``blind_trials.csv`` and ``blind_summary.csv``.
"""

from __future__ import annotations

import logging
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from ttvsurvey import lightcurves as lcm
from ttvsurvey.config import RESULTS_DIR, SETTINGS
from ttvsurvey.injection import inject
from ttvsurvey.limits import worker_count
from ttvsurvey.recovery import classify_period
from ttvsurvey.step_injection import prepare_host, select_hosts, trial_specs
from ttvsurvey.step_timing import cache_only_worker, prefetch

LOG = logging.getLogger(__name__)
WINDOW_DURATION = 0.12  # days; sets the same flattening window for every trial
PERIOD_MIN, PERIOD_MAX = 1.0, 20.0
SDE_MIN = 7.0
KEYS = ["tic_id", "period", "depth", "amplitude_min", "draw"]


def search_period(time, flux, period_max: float = PERIOD_MAX) -> tuple[float, float]:
    """Best TLS period and its signal detection efficiency, on one thread."""
    from transitleastsquares import transitleastsquares

    good = np.isfinite(flux)
    result = transitleastsquares(time[good], flux[good], verbose=False).power(
        use_threads=1,
        show_progress_bar=False,
        period_min=PERIOD_MIN,
        period_max=period_max,
        verbose=False,
    )
    return float(result.period), float(result.SDE)


def host_trial(tic: str, known: list[dict], seed: int, index: int) -> dict:
    """One injection cell, searched blind; failures are recorded."""
    row = {"tic_id": tic}
    try:
        lc = prepare_host(tic, known)
        rng = np.random.default_rng([SETTINGS.seed, seed])
        meta, spec = list(trial_specs(float(lc.time[0]), rng))[index]
        row.update(meta)
        flux = lcm.detrend(lc, [], WINDOW_DURATION, flux=inject(lc.time, lc.flux, spec))
        found, sde = search_period(lc.time, flux)
        row.update(
            found_period=found,
            sde=sde,
            period_class=classify_period(found, meta["period"]),
            status="ok",
        )
    except Exception as error:
        LOG.exception("TIC %s trial %d failed", tic, index)
        row["status"] = f"failed: {type(error).__name__}"
    return row


def summarize_blind(blind: pd.DataFrame, timing: pd.DataFrame) -> pd.DataFrame:
    """Per-bin counts: blind recovery, and blind recovery that also passes timing."""
    both = blind[blind.status == "ok"].merge(
        timing[timing.status == "ok"][[*KEYS, "planet_route_vetted", "visit_route"]], on=KEYS
    )
    found = both.period_class.eq("P") & both.sde.ge(SDE_MIN)
    timed = both.planet_route_vetted.astype(bool) | both.visit_route.astype(bool)
    both = both.assign(blind_recovered=found, end_to_end=found & timed)
    return (
        both.groupby(["depth", "period", "amplitude_min"])
        .agg(
            n=("status", "size"),
            blind_recovered=("blind_recovered", "sum"),
            end_to_end=("end_to_end", "sum"),
        )
        .reset_index()
    )


def run(workers: int = 30) -> None:
    hosts, known = select_hosts()
    tasks = [
        (tic, known[tic], seed, index)
        for seed, tic in enumerate(hosts)
        for index in range(len(list(trial_specs(0.0, np.random.default_rng(0)))))
    ]
    rows = []
    prefetch(hosts)
    with ProcessPoolExecutor(
        max_workers=worker_count(workers), initializer=cache_only_worker
    ) as pool:
        for i, row in enumerate(pool.map(host_trial, *zip(*tasks)), 1):
            rows.append(row)
            if i % 100 == 0:
                LOG.info("%d/%d blind trials", i, len(tasks))
    blind = pd.DataFrame(rows)
    blind.to_csv(RESULTS_DIR / "blind_trials.csv", index=False)
    timing = pd.read_csv(RESULTS_DIR / "injection_trials.csv", dtype={"tic_id": str})
    summarize_blind(blind, timing).to_csv(RESULTS_DIR / "blind_summary.csv", index=False)
