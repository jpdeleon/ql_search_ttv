"""Step 8: the pre-registered ranking rule."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import beta

REQUIRED = (
    "credible_transit",
    "member_matched",
    "novelty_checked",
    "timing_pass",
    "vetting_pass",
)


def false_alarm_rate(n_false: int, n_controls: int) -> tuple[float, float, bool]:
    """(rate, one-sided 95% upper bound, is_upper_limit_only)."""
    if n_controls <= 0:
        return np.nan, np.nan, False
    upper = 1.0 if n_false >= n_controls else float(
        beta.ppf(0.95, n_false + 1, n_controls - n_false)
    )
    return n_false / n_controls, upper, n_false == 0


def assign_tier(row) -> int:
    secure = (
        row.independent_confirmation
        and row.n_visits >= 2
        and row.membership_secure
        and row.cycle_resolved
    )
    return 1 if secure else 2


def rank_candidates(rows: pd.DataFrame) -> pd.DataFrame:
    """Qualifying objects ordered by tier, false-alarm rate, visits, TIC, planet."""
    if rows.empty:
        return pd.DataFrame(columns=["rank", "tier", *rows.columns])
    keep = rows[list(REQUIRED)].astype(bool).all(axis=1) & ~rows.previously_reported.astype(bool)
    kept = rows[keep]
    if kept.empty:
        return pd.DataFrame(columns=["rank", "tier", *rows.columns])
    ranked = (
        kept.assign(
            tier=[assign_tier(r) for r in kept.itertuples()],
            _tic=kept.tic_id.astype("int64"),
        )
        .sort_values(
            ["tier", "false_alarm_rate", "n_visits", "_tic", "planet_id"],
            ascending=[True, True, False, True, True],
            na_position="last",
        )
        .drop(columns="_tic")
        .reset_index(drop=True)
    )
    ranked.insert(0, "rank", np.arange(1, len(ranked) + 1))
    return ranked
