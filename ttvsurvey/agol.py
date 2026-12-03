"""Benchmark targets named in Agol & Fabrycky's TTV/TDV review (arXiv:1706.09849).

``data/agol2025_targets.csv`` lists every exoplanet system the review names.
They are timed as benchmarks and never enter the young-cluster ranking.
"""

from __future__ import annotations

import logging

import pandas as pd

from ttvsurvey.config import CATALOG_DIR, RESULTS_DIR, ROOT, WAKAI_DIR
from ttvsurvey.signals import from_nexsci, from_toi

LOG = logging.getLogger(__name__)
TARGETS = ROOT / "data" / "agol2025_targets.csv"


def resolve(
    systems: pd.DataFrame,
    planets: pd.DataFrame,
    tois: pd.DataFrame,
    candidates: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """One row per transiting planet; systems without one keep a single row.

    ``candidates`` (TOI signals) are used only for a system NExScI does not list.
    """
    rows = []
    for item in systems.itertuples():
        found = planets[planets.hostname == item.system]
        if found.empty and pd.notna(item.toi_number):
            tics = tois[tois.TOI.astype(int) == int(item.toi_number)]["TIC ID"].astype(str)
            found = planets[planets.tic_id.isin(tics)]
        base = {"system": item.system, "review_name": item.review_name}
        status = "in NExScI"
        if found.empty and candidates is not None and pd.notna(item.toi_number):
            number = f"TOI-{int(item.toi_number)}"
            found = candidates[candidates.hostname == number]
            status = "TOI candidate"
        if found.empty:
            rows.append({**base, "status": "no transiting planet in NExScI"})
        rows.extend(
            {**base, "status": status, **planet} for planet in found.to_dict("records")
        )
    return pd.DataFrame(rows)


def table() -> pd.DataFrame:
    planets = from_nexsci(CATALOG_DIR / "nexsci_transiting_all.csv")
    path = WAKAI_DIR / "TOIs.csv"
    return resolve(pd.read_csv(TARGETS), planets, pd.read_csv(path), from_toi(path))


def run(workers: int = 30) -> None:
    """Write the resolved target list and time every planet with an ephemeris."""
    from ttvsurvey import step_timing

    resolved = table()
    resolved.to_csv(RESULTS_DIR / "agol2025_planets.csv", index=False)
    usable = resolved[
        resolved.status.isin(["in NExScI", "TOI candidate"])
        & resolved.period.gt(0)
        & resolved.t0_bjd.notna()
        & resolved.tic_id.fillna("").ne("")
    ]
    LOG.info("%d of %d rows have an ephemeris to time", len(usable), len(resolved))
    step_timing.run(usable, "agol2025", workers=workers)
