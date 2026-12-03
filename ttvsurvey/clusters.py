"""Step 4: freeze the young-cluster target list with an audit table."""

from __future__ import annotations

import re

import pandas as pd

from ttvsurvey.config import SETTINGS, Settings


def normalize_name(name: str) -> str:
    return re.sub(r"[\s_\-.]", "", str(name)).lower()


def combine_ages(
    estimates: pd.DataFrame,
    priority: tuple[str, ...],
    settings: Settings = SETTINGS,
) -> pd.DataFrame:
    """One row per cluster: preferred age, every estimate, and a conflict flag.

    ``estimates`` has columns cluster, age_myr, source (optional age_lo, age_hi).
    """
    rank = {source: i for i, source in enumerate(priority)}
    ordered = estimates.dropna(subset=["age_myr"]).assign(
        _rank=lambda d: d.source.map(rank).fillna(len(rank))
    )
    rows = []
    for cluster, group in ordered.sort_values("_rank").groupby("cluster", sort=True):
        best = group.iloc[0]
        ratio = group.age_myr.max() / max(group.age_myr.min(), 1e-3)
        rows.append(
            {
                "cluster": cluster,
                "age_myr": best.age_myr,
                "age_lo_myr": best.get("age_lo"),
                "age_hi_myr": best.get("age_hi"),
                "age_source": best.source,
                "age_all": ";".join(
                    f"{s}:{a:.6g}" for s, a in zip(group.source, group.age_myr)
                ),
                "age_conflict": bool(ratio > settings.age_conflict_ratio),
            }
        )
    return pd.DataFrame(rows)


def apply_cuts(
    members: pd.DataFrame,
    ages: pd.DataFrame,
    settings: Settings = SETTINGS,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split memberships into (selected, audit); audit rows carry a ``reason``."""
    joined = members.merge(ages, on="cluster", how="left")
    reason = pd.Series("", index=joined.index)
    reason[joined.age_myr >= settings.age_max_myr] = "too_old"
    reason[joined.age_myr.isna()] = "no_age"
    reason[~(joined.probability >= settings.probability_min)] = "low_probability"
    joined = joined.assign(
        reason=reason,
        below_100myr=joined.age_myr < settings.young_age_myr,
        n_memberships=joined.groupby("gaia_dr3_id").cluster.transform("size"),
    )
    selected = joined[joined.reason == ""].drop(columns="reason")
    audit = joined[joined.reason != ""]
    return selected.reset_index(drop=True), audit.reset_index(drop=True)
