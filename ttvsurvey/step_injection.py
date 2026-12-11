"""Step 6 calibration: constant and variable injections in real cluster light curves.

Known transits are removed, a synthetic planet is multiplied into the raw flux,
and the same ephemeris-seeded detrending, timing and automated vetting are run.
Blind period searches are not repeated, so recovery is an upper bound on what a
blind search would find.
"""

from __future__ import annotations

import itertools
import logging
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
import pandas as pd

from ttvsurvey import lightcurves as lcm
from ttvsurvey.config import MINUTES_PER_DAY, RESULTS_DIR, SETTINGS
from ttvsurvey.injection import InjectionSpec, inject
from ttvsurvey.limits import worker_count
from ttvsurvey.ranking import false_alarm_rate
from ttvsurvey.step_timing import (
    cache_only_worker,
    ephemeris,
    first_light_curve,
    prefetch,
    rotation_period,
    vet,
)
from ttvsurvey.timing import Ephem, local_visits, time_planet

LOG = logging.getLogger(__name__)
PERIODS = (3.0, 6.0, 12.0)
DEPTHS = (0.001, 0.003, 0.01)
AMPLITUDES_MIN = (0.0, 0.0, 10.0, 30.0)  # two constant draws per cell
MAX_HOSTS = 40
MAX_SECTORS = 6


def _trim(lc: lcm.LightCurve) -> lcm.LightCurve:
    keep = np.isin(lc.sector, np.unique(lc.sector)[:MAX_SECTORS])
    return replace(lc, time=lc.time[keep], flux=lc.flux[keep], sector=lc.sector[keep])


def _without(lc: lcm.LightCurve, ephems) -> lcm.LightCurve:
    keep = ~lcm.transit_mask(lc.time, ephems)
    return replace(lc, time=lc.time[keep], flux=lc.flux[keep], sector=lc.sector[keep])


def trial_specs(start: float, rng: np.random.Generator):
    """Yield (row metadata, InjectionSpec) for every cell, in a fixed order."""
    for period, depth, (draw, minutes) in itertools.product(
        PERIODS, DEPTHS, enumerate(AMPLITUDES_MIN)
    ):
        spec = InjectionSpec(
            period=period,
            t0=float(start + rng.uniform(0, period)),
            duration=0.12 * (period / 6.0) ** (1 / 3),
            depth=depth,
            amplitude=minutes / MINUTES_PER_DAY,
            super_period=float(rng.uniform(80, 600)),
            phase=float(rng.uniform(0, 2 * np.pi)),
        )
        meta = {
            "period": period, "depth": depth, "amplitude_min": minutes,
            "draw": draw, "super_period": spec.super_period,
            "injected_t0": spec.t0, "injected_duration_days": spec.duration,
            "modulation_phase_rad": spec.phase,
        }
        yield meta, spec


def prepare_host(tic: str, known: list[dict]) -> lcm.LightCurve | None:
    """The host light curve with its known transits removed."""
    found = first_light_curve(int(tic))
    if found is None:
        return None
    return _without(_trim(found), [ephemeris(pd.Series(r)) for r in known])


def host_trials(tic: str, known: list[dict], seed: int) -> list[dict]:
    """Every injection cell for one host; an empty list if it has no data."""
    try:
        lc = prepare_host(tic, known)
        if lc is None:
            return []
        prot = rotation_period(lc.time, lc.flux, np.zeros(lc.time.size, bool))
        scatter = float(np.nanstd(lc.flux))
    except Exception:
        LOG.exception("TIC %s could not be prepared", tic)
        return []
    rng = np.random.default_rng([SETTINGS.seed, seed])
    rows = []
    for meta, spec in trial_specs(float(lc.time[0]), rng):
        period, duration = spec.period, spec.duration
        row = {
            "tic_id": tic, **meta, "prot": prot,
            "flux_scatter": scatter, "baseline_d": float(np.ptp(lc.time)),
        }
        try:
            injected = replace(lc, flux=inject(lc.time, lc.flux, spec))
            ephem = Ephem(period, spec.t0, duration)
            timing = time_planet(
                injected.time, lcm.detrend(injected, [ephem], duration), ephem
            )
            vetted = vet(injected, ephem, timing, prot)
            visits, _ = local_visits(injected.time, injected.flux, ephem, n_injections=5)
            route = bool(
                visits["n_usable_visits"] >= SETTINGS.min_visits_visit_route
                and visits["local_visit_pvalue"] < SETTINGS.pvalue_max
            )
            row.update(
                status="ok",
                n_timed=timing.summary["n_timed"],
                planet_route=timing.summary["planet_route_pass"],
                planet_route_vetted=bool(
                    timing.summary["planet_route_pass"] and vetted["vetting_pass"]
                ),
                visit_route=route,
                n_usable_visits=visits["n_usable_visits"],
            )
        except Exception as error:  # noqa: BLE001 - recorded, outside the denominator
            row["status"] = f"failed: {type(error).__name__}"
        rows.append(row)
    return rows


def summarize(trials: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Detections with denominators and one-sided upper bounds per bin."""
    good = trials[trials.status == "ok"]
    rows = []
    for key, group in good.groupby(by):
        key = key if isinstance(key, tuple) else (key,)
        row = dict(zip(by, key))
        row["n"] = len(group)
        for column in ("planet_route", "planet_route_vetted", "visit_route"):
            k = int(group[column].astype(bool).sum())
            rate, upper, _ = false_alarm_rate(k, len(group))
            row.update({f"{column}_k": k, f"{column}_rate": rate, f"{column}_upper95": upper})
        rows.append(row)
    return pd.DataFrame(rows)


def select_hosts() -> tuple[list[str], dict[str, list[dict]]]:
    """The seeded host sample and the known signals to remove from each."""
    inventory = pd.read_csv(RESULTS_DIR / "inventory_young.csv", dtype={"tic_id": str})
    unique = inventory.drop_duplicates("planet_id")
    timing = pd.read_csv(RESULTS_DIR / "discovery_timing.csv", dtype={"tic_id": str})
    usable = timing[timing.author.eq("SPOC")].tic_id.drop_duplicates()
    rng = np.random.default_rng(SETTINGS.seed)
    hosts = sorted(rng.permutation(usable.to_numpy())[:MAX_HOSTS])
    known = {t: g.to_dict("records") for t, g in unique.groupby("tic_id")}
    return hosts, known


def run(workers: int = 24) -> None:
    hosts, known = select_hosts()
    prefetch(hosts)
    with ProcessPoolExecutor(
        max_workers=worker_count(workers), initializer=cache_only_worker
    ) as pool:
        batches = pool.map(
            host_trials, hosts, [known[t] for t in hosts], range(len(hosts))
        )
        trials = pd.DataFrame([row for batch in batches for row in batch])
    trials.to_csv(RESULTS_DIR / "injection_trials.csv", index=False)
    summarize(trials, ["depth", "period", "amplitude_min"]).to_csv(
        RESULTS_DIR / "injection_summary.csv", index=False
    )
    constant = trials[trials.amplitude_min == 0]
    summarize(constant, ["depth"]).to_csv(RESULTS_DIR / "false_alarms.csv", index=False)
    quartile = pd.qcut(trials.flux_scatter, 4, labels=False, duplicates="drop")
    summarize(
        trials.assign(variability_quartile=quartile), ["variability_quartile", "amplitude_min"]
    ).to_csv(RESULTS_DIR / "injection_by_variability.csv", index=False)
    LOG.info("%d trials on %d hosts", len(trials), len(hosts))
