"""Step 1: NExScI positive controls, held-out split and matched controls."""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd
import requests

from ttvsurvey.config import CATALOG_DIR, RESULTS_DIR, USER_AGENT
from ttvsurvey.provenance import write_snapshot
from ttvsurvey.samples import match_controls, split_holdout

LOG = logging.getLogger(__name__)
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TTV_QUERY = (
    "select pl_name,hostname,tic_id,ttv_flag,st_age,pl_orbper,pl_tranmid,pl_trandur "
    "from pscomppars where tran_flag=1 and ttv_flag=1 order by pl_name"
)
ALL_QUERY = (
    "select pl_name,hostname,tic_id,ttv_flag,st_age,pl_orbper,pl_tranmid,pl_trandur,"
    "pl_trandep,ra,dec,sy_pmra,sy_pmdec,sy_tmag from pscomppars "
    "where tran_flag=1 order by pl_name"
)


def _fetch(query: str, path: Path) -> pd.DataFrame:
    reply = requests.get(
        TAP,
        params={"query": query, "format": "csv"},
        headers={"User-Agent": USER_AGENT},
        timeout=180,
    )
    reply.raise_for_status()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(reply.text)
    write_snapshot(path, query=query, source=TAP)
    return pd.read_csv(path)


def sample() -> dict:
    """Step 1: positive controls, held-out split and matched controls."""
    positives = _fetch(TTV_QUERY, CATALOG_DIR / "nexsci_transiting_ttv.csv")
    everything = _fetch(ALL_QUERY, CATALOG_DIR / "nexsci_transiting_all.csv")
    split_holdout(positives).to_csv(RESULTS_DIR / "benchmarks.csv", index=False)

    def shape(frame: pd.DataFrame) -> pd.DataFrame:
        return frame.assign(
            name=frame.pl_name, exptime=120, depth_ppm=frame.pl_trandep * 1e4
        ).dropna(subset=["depth_ppm", "sy_tmag", "pl_orbper"])

    shaped = shape(everything)
    bench = shaped[shaped.ttv_flag == 1]
    pool = shaped[(shaped.ttv_flag == 0) & ~shaped.hostname.isin(positives.hostname)]
    controls = match_controls(bench, pool, keys=["depth_ppm", "sy_tmag", "pl_orbper"])
    controls["tic_id"] = controls.control.map(everything.set_index("pl_name").tic_id)
    controls.to_csv(RESULTS_DIR / "controls.csv", index=False)
    return {"positives": len(positives), "controls_matched": int(controls.control.notna().sum())}


def run() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)
    LOG.info("%s", sample())
