"""Epoch-corrected positional match of signal hosts to Gaia DR3 cluster members."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

GAIA_DR3_EPOCH = 2016.0
ARCSEC_PER_DEG = 3600.0


def propagate(ra, dec, pmra, pmdec, years: float):
    """Linear proper motion; pmra includes cos(dec), both in mas/yr."""
    pmra, pmdec = np.nan_to_num(pmra), np.nan_to_num(pmdec)
    new_dec = dec + pmdec * years / 3.6e6
    new_ra = ra + pmra * years / 3.6e6 / np.cos(np.radians(dec))
    return new_ra, new_dec


def _unit(ra, dec) -> np.ndarray:
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
    )


def match_positions(
    stars: pd.DataFrame, members: pd.DataFrame, radius_arcsec: float = 2.0
) -> pd.DataFrame:
    """Nearest member per star within ``radius_arcsec`` at the star's epoch.

    ``stars``: star, ra, dec, epoch, pmra, pmdec. ``members``: gaia_dr3_id, ra,
    dec (epoch 2016.0), pmra, pmdec; one row per unique star.
    """
    unique = members.drop_duplicates("gaia_dr3_id").reset_index(drop=True)
    columns = ["star", "gaia_dr3_id", "sep_arcsec", "n_competing"]
    rows = []
    for epoch, group in stars.dropna(subset=["ra", "dec"]).groupby("epoch"):
        ra, dec = propagate(
            unique.ra.to_numpy(float),
            unique.dec.to_numpy(float),
            unique.pmra.to_numpy(float),
            unique.pmdec.to_numpy(float),
            float(epoch) - GAIA_DR3_EPOCH,
        )
        tree = cKDTree(_unit(ra, dec))
        points = _unit(group.ra.to_numpy(float), group.dec.to_numpy(float))
        chord = 2 * np.sin(np.radians(radius_arcsec / ARCSEC_PER_DEG) / 2)
        for star, point, hits in zip(
            group.star, points, tree.query_ball_point(points, chord)
        ):
            if not hits:
                continue
            dist = np.linalg.norm(tree.data[hits] - point, axis=1)
            best = int(np.argmin(dist))
            sep = np.degrees(2 * np.arcsin(dist[best] / 2)) * ARCSEC_PER_DEG
            rows.append((star, unique.gaia_dr3_id.iloc[hits[best]], sep, len(hits) - 1))
    return pd.DataFrame(rows, columns=columns)
