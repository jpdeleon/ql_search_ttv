"""Step 3: repeat recovery on young, active hosts, one planet at a time."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from quicklook import h5io
from quicklook.ttv_local import run_local_ttv

from ttvsurvey import step_recovery as mature
from ttvsurvey.config import BTJD_OFFSET, CATALOG_DIR, RESULTS_DIR
from ttvsurvey.signals import from_nexsci
from ttvsurvey.step_timing import ephemeris, first_light_curve, process, slug
from ttvsurvey.timing import Ephem, local_visits

LOG = logging.getLogger(__name__)
YOUNG = ("TOI-6109 b", "TOI-6109 c", "AU Mic b", "AU Mic c")


def toi6109_visits() -> pd.DataFrame:
    """Per-visit offsets of b and c on the saved S18/58/85 raw flux."""
    product = next((mature.BENCH / "results").glob("TIC384984325_*_tls.h5"))
    data = h5io.load(str(product))
    planets = from_nexsci(CATALOG_DIR / "nexsci_transiting_all.csv")
    tables = []
    for name in ("TOI-6109 b", "TOI-6109 c"):
        row = planets[planets.planet_id == name].iloc[0]
        ephem = Ephem(row.period, row.t0_bjd - BTJD_OFFSET, row.duration_h / 24)
        summary, visits = local_visits(
            np.asarray(data["time_raw"]), np.asarray(data["flux_raw"]), ephem
        )
        tables.append(visits.assign(planet=name, visit_pvalue=summary["local_visit_pvalue"]))
    return pd.concat(tables, ignore_index=True)


def raw_local_comparison(planet: str, row: dict) -> dict:
    """Compare per-transit raw-flux local fits with the published times."""
    lc = first_light_curve(int(row["tic_id"]))
    if lc is None:
        return {}
    ephem = ephemeris(pd.Series(row))
    result = run_local_ttv(
        lc.time, lc.flux, ephem.period, ephem.t0, ephem.duration, n_injections=0
    )
    if result is None:
        return {}
    singles = result.usable_singles()
    epochs = pd.DataFrame(
        {
            "tc_bjd": [ephem.t0 + s.epoch * ephem.period + s.fit.offset + BTJD_OFFSET for s in singles],
            "tc_err": [s.err for s in singles],
        }
    )
    found = mature.published_comparison(f"{planet} raw", epochs, ephem.period, table=planet)
    return {f"raw_local_{k}": v for k, v in found.items()}


def young_rows() -> list[dict]:
    planets = from_nexsci(CATALOG_DIR / "nexsci_transiting_all.csv")
    rows = []
    for name in YOUNG:
        found = planets[planets.planet_id == name]
        if found.empty:
            rows.append({"planet": name, "run": "not in catalog"})
            continue
        row = found.iloc[0].to_dict()
        siblings = planets[planets.tic_id == row["tic_id"]].to_dict("records")
        record, epochs = process(row, siblings)
        comparison = (
            mature.published_comparison(name, epochs, row["period"]) if not epochs.empty else {}
        )
        rows.append(
            {
                "planet": name,
                "run": "young targeted",
                "usable_timings": record.get("n_timed", 0),
                "rejects_linear": record.get("ttv_detected_raw"),
                "amplitude_min": record.get("amplitude_min"),
                "pvalue": record.get("pvalue"),
                "pvalue_robust": record.get("pvalue_robust"),
                "visit_pvalue": record.get("local_visit_pvalue"),
                "rotation_period_d": record.get("prot"),
                "flags": record.get("flags"),
                "sectors": record.get("sectors"),
                "status": record.get("status"),
                **comparison,
                **(raw_local_comparison(name, row) if (mature.PUBLISHED / f"{slug(name)}.csv").exists() else {}),
            }
        )
    return rows


def run() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)
    toi6109_visits().to_csv(RESULTS_DIR / "recovery_toi6109_visits.csv", index=False)
    pd.DataFrame(young_rows()).to_csv(RESULTS_DIR / "recovery_young.csv", index=False)
    LOG.info("young-host recovery written to %s", RESULTS_DIR)
