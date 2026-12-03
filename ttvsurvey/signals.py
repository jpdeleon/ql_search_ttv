"""Step 5 inputs: confirmed transiting planets, TOIs and CTOIs in one table.

Columns: planet_id, tic_id, hostname, source, disposition, ra, dec, epoch, pmra,
pmdec, period (d), t0_bjd, duration_h, depth_ppm, tmag, ttv_flag.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import Angle

from ttvsurvey.config import SETTINGS

COLUMNS = [
    "planet_id", "tic_id", "hostname", "source", "disposition", "ra", "dec", "epoch",
    "pmra", "pmdec", "period", "t0_bjd", "duration_h", "depth_ppm", "tmag", "ttv_flag",
]
REJECTED = {"FP", "FA"}
PRIORITY = {"nexsci": 0, "toi": 1, "ctoi": 2}
TIC_EPOCH = 2000.0
NEXSCI_EPOCH = 2015.5


def clean_gaia_id(value) -> str:
    match = re.search(r"(\d{10,})\s*$", str(value))
    return match.group(1) if match else ""


def clean_tic(value) -> str:
    match = re.search(r"(\d+)\s*$", str(value).split(".0")[0])
    return match.group(1) if match else ""


def _frame(**columns) -> pd.DataFrame:
    return pd.DataFrame(columns).reindex(columns=COLUMNS)


def from_nexsci(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    return _frame(
        planet_id=d.pl_name, tic_id=d.tic_id.map(clean_tic), hostname=d.hostname,
        source="nexsci", disposition="CP", ra=d.ra, dec=d.dec, epoch=NEXSCI_EPOCH,
        pmra=d.sy_pmra, pmdec=d.sy_pmdec, period=d.pl_orbper, t0_bjd=d.pl_tranmid,
        duration_h=d.pl_trandur, depth_ppm=d.pl_trandep * 1e4, tmag=d.sy_tmag,
        ttv_flag=d.ttv_flag,
    )


def _degrees(values: pd.Series, unit) -> np.ndarray:
    if values.dtype != object:
        return values.to_numpy(float)
    return Angle(values.astype(str).to_numpy(), unit=unit).degree


def from_toi(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    ids = "TOI-" + d.TOI.map(lambda x: f"{x:.2f}")
    return _frame(
        planet_id=ids, tic_id=d["TIC ID"].astype(str),
        hostname=ids.str.split(".").str[0], source="toi",
        disposition=d["TFOPWG Disposition"].fillna(d["TESS Disposition"]),
        ra=_degrees(d.RA, u.hourangle), dec=_degrees(d.Dec, u.deg), epoch=TIC_EPOCH,
        pmra=d["PM RA (mas/yr)"], pmdec=d["PM Dec (mas/yr)"],
        period=d["Period (days)"], t0_bjd=d["Epoch (BJD)"],
        duration_h=d["Duration (hours)"], depth_ppm=d["Depth (ppm)"],
        tmag=d["TESS Mag"], ttv_flag=np.nan,
    )


def from_ctoi(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    ids = "CTOI-" + d.CTOI.map(lambda x: f"{x:.2f}")
    promoted = d["Promoted to TOI"].notna()
    out = _frame(
        planet_id=ids, tic_id=d["TIC ID"].astype(str),
        hostname="TIC " + d["TIC ID"].astype(str), source="ctoi",
        disposition=d["TFOPWG Disposition"].fillna(d["User Disposition"]),
        ra=_degrees(d.RA, u.hourangle), dec=_degrees(d.Dec, u.deg), epoch=TIC_EPOCH,
        pmra=d["PM RA (mas/yr)"], pmdec=d["PM Dec (mas/yr)"],
        period=d["Period (days)"], t0_bjd=d["Transit Epoch (BJD)"],
        duration_h=d["Duration (hrs)"], depth_ppm=d["Depth ppm"],
        tmag=d["TESS Mag"], ttv_flag=np.nan,
    )
    return out[~promoted.to_numpy()].reset_index(drop=True)


def dedupe_signals(
    signals: pd.DataFrame, tolerance: float = SETTINGS.period_tolerance
) -> pd.DataFrame:
    """One row per (TIC, period); the best source wins and aliases are kept."""
    rows = []
    ordered = signals.assign(_rank=signals.source.map(PRIORITY).fillna(9))
    for _, group in ordered.sort_values(["_rank", "planet_id"]).groupby("tic_id"):
        kept: list[tuple[pd.Series, list[str]]] = []
        for _, row in group.iterrows():
            same = next(
                (
                    names
                    for first, names in kept
                    if abs(row.period / first.period - 1) < tolerance
                ),
                None,
            )
            if same is None:
                kept.append((row, [row.planet_id]))
            else:
                same.append(row.planet_id)
        rows.extend(
            {**first.drop("_rank").to_dict(), "aliases": ";".join(sorted(names))}
            for first, names in kept
        )
    return pd.DataFrame(rows)
