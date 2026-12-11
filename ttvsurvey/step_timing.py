"""Steps 6-7: ephemeris-seeded timing and automated vetting of each signal."""

from __future__ import annotations

import json
import logging
import os
import re
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from ttvsurvey import lightcurves as lcm
from ttvsurvey.config import BTJD_OFFSET, RESULTS_DIR, RUNS_DIR, SETTINGS
from ttvsurvey.downloads import MAX_REQUESTS
from ttvsurvey.limits import init_worker, worker_count
from ttvsurvey.timing import Ephem, Timing, local_visits, time_planet
from ttvsurvey.vetting import correlation, drop_tests, duration_pinned, event_flags, transit_activity_flags

LOG = logging.getLogger(__name__)
AUTHOR_ORDER = ("SPOC", "TESS-SPOC", "QLP")
CORRELATION_PVALUE = 0.01
ROTATION_PERIODS = (0.2, 30.0)
DEFAULT_DURATION_H = 3.0


def slug(planet_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9.+-]+", "_", planet_id).strip("_")


def ephemeris(row) -> Ephem:
    hours = row.duration_h if np.isfinite(row.duration_h) and row.duration_h > 0 else DEFAULT_DURATION_H
    t0 = row.t0_bjd - BTJD_OFFSET if row.t0_bjd > BTJD_OFFSET / 2 else row.t0_bjd
    return Ephem(float(row.period), float(t0), float(hours / 24))


def first_light_curve(tic: int, skip: str = "") -> lcm.LightCurve | None:
    for author in AUTHOR_ORDER:
        if author == skip:
            continue
        found = lcm.fetch(tic, author)
        if found is not None:
            return found
    return None


def rotation_period(time: np.ndarray, flux: np.ndarray, mask: np.ndarray) -> float:
    ok = ~mask & np.isfinite(flux)
    if ok.sum() < 100:
        return np.nan
    t, f = time[ok][::5], flux[ok][::5]
    frequency = np.linspace(1 / ROTATION_PERIODS[1], 1 / ROTATION_PERIODS[0], 20000)
    power = LombScargle(t, f - np.median(f)).power(frequency)
    return float(1 / frequency[np.argmax(power)])


def local_slope(time, flux, tc: float, duration: float) -> float:
    near = (np.abs(time - tc) < 3 * duration) & (np.abs(time - tc) > 0.6 * duration)
    near &= np.isfinite(flux)
    if near.sum() < 10:
        return np.nan
    return float(np.polyfit(time[near] - tc, flux[near], 1)[0])


def _epoch_quality(lc, ephem, times):
    activity = transit_activity_flags(lc.time, lc.flux, times)
    pinned = duration_pinned([t.duration for t in times], ephem.duration)
    return [event_flags(lc.time, t.tc, t.duration, lc.momentum_dumps) + labels
            + (["duration_pinned"] if pin else []) for t, labels, pin in zip(times, activity, pinned)]


def vet(lc: lcm.LightCurve, ephem: Ephem, timing: Timing, prot: float, events=None) -> dict:
    """Automated checks; ``flags`` lists every reason for doubt."""
    times = timing.times
    if len(times) < SETTINGS.min_transits:
        return {"vetting_pass": False, "flags": "too_few_transits"}
    if events is None:
        events = _epoch_quality(lc, ephem, times)
    clean = tuple(t for t, f in zip(times, events) if not f)
    drops = drop_tests(times)
    clean_drops = drop_tests(clean)
    oc = timing.epochs.oc_min.to_numpy()
    phase = (np.array([t.tc for t in times]) / prot) % 1.0 if prot > 0 else np.full(len(times), np.nan)
    slopes = [local_slope(lc.time, lc.flux, t.tc, t.duration) for t in times]
    checks = {
        "rotation_sin": correlation(oc, np.sin(2 * np.pi * phase)),
        "rotation_cos": correlation(oc, np.cos(2 * np.pi * phase)),
        "depth": correlation(oc, [t.depth for t in times]),
        "duration": correlation(oc, [t.duration for t in times]),
        "local_slope": correlation(oc, slopes),
    }
    flags = [f"oc_correlates_{k}" for k, (_, p) in checks.items() if p < CORRELATION_PVALUE]
    if not drops["survives_drop_epoch"]:
        flags.append("one_epoch_drives_signal")
    if drops["survives_drop_visit"] is False:
        flags.append("one_visit_drives_signal")
    if not (len(clean) >= SETTINGS.min_transits and clean_drops["survives_drop_epoch"]):
        flags.append("fails_without_flagged_events")
    if timing.summary["snr_median"] < SETTINGS.snr_median_min:
        flags.append("low_transit_snr")
    ratio = ephem.period / prot if prot > 0 else np.nan
    if np.isfinite(ratio):
        harmonic = max(round(ratio), 1)
        if abs(ratio / harmonic - 1) < 0.02 or abs(prot / ephem.period / max(round(prot / ephem.period), 1) - 1) < 0.02:
            flags.append("rotation_alias")
    return {
        "vetting_pass": not flags,
        "flags": ";".join(flags),
        "n_clean": len(clean),
        **drops,
        **{f"rho_{k}": r for k, (r, _) in checks.items()},
    }


def covered_count(time: np.ndarray, ephem: Ephem) -> int:
    epochs = np.round((time - ephem.t0) / ephem.period)
    near = np.abs(time - ephem.t0 - epochs * ephem.period) < ephem.duration / 2
    return int(np.unique(epochs[near]).size)


def process(row: dict, siblings: list[dict], runs: Path | None = None) -> tuple[dict, pd.DataFrame]:
    """One planet: fetch, detrend, time, test visits and vet. Never raises."""
    record = {"planet_id": row["planet_id"], "tic_id": str(row["tic_id"])}
    try:
        item = pd.Series(row)
        lc = first_light_curve(int(item.tic_id))
        if lc is None:
            return {**record, "status": "no_light_curve"}, pd.DataFrame()
        ephem = ephemeris(item)
        others = [ephemeris(pd.Series(s)) for s in siblings] or [ephem]
        flat = lcm.detrend(lc, others, ephem.duration)
        timing = time_planet(lc.time, flat, ephem)
        visit_summary, visits = local_visits(lc.time, lc.flux, ephem)
        mask = lcm.transit_mask(lc.time, others)
        prot = rotation_period(lc.time, lc.flux, mask)
        visit_pass = bool(
            visit_summary["n_usable_visits"] >= SETTINGS.min_visits_visit_route
            and visit_summary["local_visit_pvalue"] < SETTINGS.pvalue_max
        )
        events = _epoch_quality(lc, ephem, timing.times)
        record.update(
            status="timed" if timing.times else "no_usable_transit",
            author=lc.meta["author"],
            sectors=" ".join(map(str, lc.meta["sectors"])),
            cadence_s=" ".join(str(lc.meta["cadence_s"][k]) for k in sorted(lc.meta["cadence_s"], key=int)),
            quality_mask=lc.meta["quality_mask"],
            n_covered=covered_count(lc.time, ephem),
            ref_period=ephem.period,
            ref_t0_bjd=ephem.t0 + BTJD_OFFSET,
            duration_h=ephem.duration * 24,
            prot=prot,
            **timing.summary,
            **visit_summary,
            visit_route_pass=visit_pass,
            **vet(lc, ephem, timing, prot, events),
        )
        out = (RUNS_DIR if runs is None else runs) / slug(row["planet_id"])
        out.mkdir(parents=True, exist_ok=True)
        (out / "summary.json").write_text(json.dumps(record, indent=2, default=str) + "\n")
        timing.epochs.to_csv(out / "epochs.csv", index=False)
        visits.to_csv(out / "visits.csv", index=False)
        sector = [int(lc.sector[np.argmin(np.abs(lc.time + BTJD_OFFSET - t))]) for t in timing.epochs.tc_bjd]
        quality = [";".join(labels) for labels in events]
        epochs = timing.epochs.assign(
            planet_id=row["planet_id"], tic_id=record["tic_id"], sector=sector,
            quality_flags=quality, author=lc.meta["author"],
        )
        return record, epochs
    except Exception as error:  # one bad star must not stop the survey; record it
        LOG.exception("%s failed", row["planet_id"])
        return {**record, "status": f"failed: {type(error).__name__}: {error}"}, pd.DataFrame()


def prefetch(tics) -> list[str]:
    """Download light curves with a few threads; returns the TICs that failed."""

    def one(tic: str) -> str | None:
        try:
            first_light_curve(int(tic))
        except Exception as error:  # noqa: BLE001 - the worker records this target
            LOG.warning("TIC %s prefetch failed: %s", tic, error)
            return tic
        return None

    with ThreadPoolExecutor(max_workers=MAX_REQUESTS) as pool:
        return [tic for tic in pool.map(one, sorted({str(t) for t in tics})) if tic]


def cache_only_worker() -> None:
    """Pool initializer: apply the server limits and forbid downloads."""
    init_worker()
    os.environ[lcm.CACHE_ONLY] = "1"


def run(table: pd.DataFrame, name: str, workers: int = 24) -> pd.DataFrame:
    """Time every row of ``table``; writes <name>_timing.csv and <name>_epochs.csv."""
    unique = table.drop_duplicates("planet_id")
    hosts = {tic: g.to_dict("records") for tic, g in unique.groupby("tic_id")}
    records, epochs = [], []
    prefetch(hosts)
    with ProcessPoolExecutor(
        max_workers=worker_count(workers), initializer=cache_only_worker
    ) as pool:
        futures = [pool.submit(process, r, hosts[r["tic_id"]]) for r in unique.to_dict("records")]
        for i, future in enumerate(as_completed(futures), 1):
            record, table_ = future.result()
            records.append(record)
            epochs.append(table_)
            LOG.info("%d/%d %s %s", i, len(futures), record["planet_id"], record["status"])
    result = pd.DataFrame(records).sort_values("planet_id")
    result.to_csv(RESULTS_DIR / f"{name}_timing.csv", index=False)
    pd.concat(epochs, ignore_index=True).to_csv(RESULTS_DIR / f"{name}_epochs.csv", index=False)
    return result
