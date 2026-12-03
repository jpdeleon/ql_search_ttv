"""Step 5: join transit signals to members and keep an explicit denominator."""

from __future__ import annotations

import json
import logging

import pandas as pd

from ttvsurvey.config import CATALOG_DIR, RESULTS_DIR, ROOT, WAKAI_DIR
from ttvsurvey.crossmatch import match_positions
from ttvsurvey.signals import REJECTED, dedupe_signals, from_ctoi, from_nexsci, from_toi
from ttvsurvey.step_targets import load_members

LOG = logging.getLogger(__name__)


def inventory() -> dict:
    """Step 5: join signals to members and keep an explicit denominator."""
    signals = pd.concat(
        [
            from_nexsci(CATALOG_DIR / "nexsci_transiting_all.csv"),
            from_toi(WAKAI_DIR / "TOIs.csv"),
            from_ctoi(WAKAI_DIR / "CTOIs.csv"),
        ],
        ignore_index=True,
    )
    rejected = signals.disposition.astype(str).str.strip().isin(REJECTED)
    periodic = signals.period > 0
    live = signals[~rejected & periodic & (signals.tic_id != "")]
    planets = dedupe_signals(live)
    members = load_members()
    stars = planets.assign(star=planets.tic_id + "|" + planets.epoch.astype(str))
    matched = match_positions(
        stars.drop_duplicates("star")[["star", "ra", "dec", "epoch", "pmra", "pmdec"]],
        members,
    )
    joined = stars.merge(matched, on="star").drop(columns="star")
    selected = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    keep = selected.drop(columns=["ra", "dec", "pmra", "pmdec"])
    young = joined.merge(keep, on="gaia_dr3_id")
    audit = joined[~joined.gaia_dr3_id.isin(selected.gaia_dr3_id)].merge(
        pd.read_parquet(ROOT / "cache" / "members_audit.parquet")[
            ["gaia_dr3_id", "cluster", "probability", "age_myr", "reason"]
        ],
        on="gaia_dr3_id",
    )
    young.to_csv(RESULTS_DIR / "inventory_young.csv", index=False)
    audit.to_csv(RESULTS_DIR / "inventory_audit.csv", index=False)
    funnel = {
        "member_stars_selected": int(selected.gaia_dr3_id.nunique()),
        "signal_rows_read": len(signals),
        "signal_rows_rejected_fp_fa": int(rejected.sum()),
        "signal_rows_without_period": int((~periodic).sum()),
        "unique_signals": len(planets),
        "signals_matched_to_any_member": len(joined),
        "young_signals": int(young.planet_id.nunique()),
        "young_hosts": int(young.gaia_dr3_id.nunique()),
        "audited_signals": int(audit.planet_id.nunique()),
    }
    (RESULTS_DIR / "inventory_funnel.json").write_text(json.dumps(funnel, indent=2) + "\n")
    return funnel


def run() -> None:
    LOG.info("%s", inventory())
