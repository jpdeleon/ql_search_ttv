"""Screen per-sector transit searches: does a period repeat, and where is it?"""

from __future__ import annotations

import numpy as np

from ttvsurvey.blends import MAX_OFFSET_ARCSEC

PERIOD_TOLERANCE = 0.01
MIN_PEAK_SDE = 7.0  # weaker peaks do not count as a detection in a sector
MIN_MEDIAN_SDE = 9.0
MIN_MATCHING_SECTORS = 3
MIN_MATCH_FRACTION = 0.5
MIN_PERIOD_DAYS = 1.0  # shorter peaks in these stars are mostly variability
MIN_IMAGES = 2


def summarize_star(products: list[dict]) -> dict:
    """The period most sectors agree on, from one star's per-sector searches.

    Each product needs ``sector``, ``period``, ``sde``, ``t0`` and ``duration``.
    A sector searched at several exposure times counts once.
    """
    sectors = {p["sector"] for p in products}
    strong = [p for p in products if p["sde"] >= MIN_PEAK_SDE and p["period"] > 0]
    best_group: dict[int, dict] = {}
    best_score = (0, 0.0)
    for seed in strong:
        group: dict[int, dict] = {}
        for p in sorted(strong, key=lambda item: -item["sde"]):
            if abs(p["period"] / seed["period"] - 1) < PERIOD_TOLERANCE:
                group.setdefault(p["sector"], p)
        score = (len(group), sum(p["sde"] for p in group.values()))
        if score > best_score:
            best_group, best_score = group, score
    matched = sorted(best_group.values(), key=lambda p: -p["sde"])
    return {
        "n_sectors": len(sectors),
        "n_match": len(matched),
        "period": float(np.median([p["period"] for p in matched])) if matched else np.nan,
        "median_sde": float(np.median([p["sde"] for p in matched])) if matched else np.nan,
        "match_sectors": sorted(best_group),
        "ephemerides": matched,
    }


def passes_repeat(star: dict) -> bool:
    return bool(
        star["n_match"] >= MIN_MATCHING_SECTORS
        and star["n_match"] >= MIN_MATCH_FRACTION * star["n_sectors"]
        and star["median_sde"] >= MIN_MEDIAN_SDE
        and star["period"] >= MIN_PERIOD_DAYS
    )


def classify_position(offsets) -> str:
    """Verdict from per-sector difference-image offsets in arcsec."""
    values = [x for x in offsets if np.isfinite(x)]
    if not values:
        return "no_data"
    if len(values) < MIN_IMAGES:
        return "unresolved"
    if all(x <= MAX_OFFSET_ARCSEC for x in values):
        return "on_target"
    if all(x > MAX_OFFSET_ARCSEC for x in values):
        return "off_target"
    return "unresolved"
