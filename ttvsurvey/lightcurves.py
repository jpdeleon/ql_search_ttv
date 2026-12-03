"""Fetch, cache, stitch and detrend TESS light curves (times in BTJD)."""

from __future__ import annotations

import json
import logging
import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from wotan import flatten

from ttvsurvey.config import ROOT, SETTINGS
from ttvsurvey.downloads import with_backoff

LOG = logging.getLogger(__name__)
CACHE = ROOT / "cache" / "lightcurves"
MOMENTUM_DUMP_BIT = 32
AUTHORS = {"SPOC": 120, "TESS-SPOC": None, "QLP": None}
TRANSIT_MASK_DURATIONS = 1.5
CACHE_ONLY = "TTVSURVEY_CACHE_ONLY"  # set inside process-pool workers


@dataclass(frozen=True)
class LightCurve:
    time: np.ndarray
    flux: np.ndarray
    sector: np.ndarray
    momentum_dumps: np.ndarray
    meta: dict


def _download(tic: int, author: str) -> LightCurve | None:
    import lightkurve as lk

    exptime = AUTHORS[author]
    kwargs = {"author": author, "mission": "TESS"}
    if exptime:
        kwargs["exptime"] = exptime
    search = lk.search_lightcurve(f"TIC {tic}", **kwargs)
    # A cone search can return neighbours; keep the requested star only.
    if len(search):
        search = search[[str(n).strip() == str(tic) for n in search.target_name]]
    if not len(search):
        return None
    time, flux, sector, dumps, products, cadences = [], [], [], [], [], {}
    seen: set[int] = set()
    for i in range(len(search)):
        item = search[i].download(quality_bitmask="none")
        if item is None or int(item.sector) in seen:
            continue
        number = item.sector
        seen.add(number)
        t = np.asarray(item.time.value, float)
        f = np.asarray(getattr(item.flux, "value", item.flux), float)
        quality = np.asarray(getattr(item.quality, "value", item.quality), int)
        dumps.append(t[(quality & MOMENTUM_DUMP_BIT) > 0])
        mask = lk.utils.TessQualityFlags.create_quality_mask(quality, "default")
        if author == "QLP":
            mask &= quality == 0
        good = mask & np.isfinite(t) & np.isfinite(f)
        if good.sum() < 100:
            continue
        t, f = t[good], f[good] / np.nanmedian(f[good])
        time.append(t)
        flux.append(f)
        sector.append(np.full(t.size, number))
        cadences[number] = round(float(np.median(np.diff(t))) * 86400)
        products.append(str(item.meta.get("FILENAME", "")).split("/")[-1])
    if not time:
        return None
    t = np.concatenate(time)
    order = np.argsort(t)
    meta = {
        "tic_id": int(tic),
        "author": author,
        "flux_column": "default (PDCSAP for SPOC)",
        "quality_mask": "lightkurve default",
        "sectors": sorted(cadences),
        "cadence_s": cadences,
        "products": products,
    }
    return LightCurve(
        t[order],
        np.concatenate(flux)[order],
        np.concatenate(sector)[order],
        np.sort(np.concatenate(dumps)),
        meta,
    )


def fetch(tic: int, author: str = "SPOC", cache: Path = CACHE) -> LightCurve | None:
    """Cached download; None when the pipeline has no product for this star."""
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / f"TIC{tic}_{author}.npz"
    missing = path.with_suffix(".missing")
    if path.exists():
        data = np.load(path, allow_pickle=False)
        return LightCurve(
            data["time"],
            data["flux"],
            data["sector"],
            data["momentum_dumps"],
            json.loads(str(data["meta"])),
        )
    if missing.exists():
        return None
    if os.environ.get(CACHE_ONLY):
        raise LookupError(f"TIC {tic} {author} is not cached; prefetch it first")
    result = with_backoff(lambda: _download(tic, author))
    if result is None:
        missing.touch()
        return None
    np.savez_compressed(
        path,
        time=result.time,
        flux=result.flux,
        sector=result.sector,
        momentum_dumps=result.momentum_dumps,
        meta=json.dumps(result.meta),
    )
    return result


def transit_mask(time: np.ndarray, ephems, durations: float = TRANSIT_MASK_DURATIONS):
    """True inside any listed transit; wide enough to cover modest TTVs."""
    mask = np.zeros(time.size, dtype=bool)
    for e in ephems:
        phase = (time - e.t0 + 0.5 * e.period) % e.period - 0.5 * e.period
        mask |= np.abs(phase) < durations * e.duration
    return mask


def detrend(lc: LightCurve, ephems, duration: float, flux: np.ndarray | None = None):
    """Biweight-flatten each sector with the listed transits masked."""
    values = lc.flux if flux is None else flux
    window = max(
        SETTINGS.flatten_window_min_days, SETTINGS.flatten_window_durations * duration
    )
    mask = transit_mask(lc.time, ephems)
    out = np.full(values.size, np.nan)
    for number in np.unique(lc.sector):
        sel = lc.sector == number
        t, f, m = lc.time[sel], values[sel], mask[sel]
        _, trend = flatten(
            t[~m],
            f[~m],
            method="biweight",
            window_length=window,
            edge_cutoff=0.0,
            break_tolerance=0.5,
            return_trend=True,
        )
        finite = np.isfinite(trend)
        if finite.sum() < 2:
            continue
        out[sel] = f / np.interp(t, t[~m][finite], trend[finite])
    return out
