"""Step 1: held-out split and matched control sample."""

from __future__ import annotations

import hashlib
import math

import numpy as np
import pandas as pd

from ttvsurvey.config import SETTINGS


def _digest(name: str, seed: int) -> str:
    return hashlib.sha256(f"{seed}:{name}".encode()).hexdigest()


def split_holdout(
    frame: pd.DataFrame,
    fraction: float = SETTINGS.holdout_fraction,
    seed: int = SETTINGS.seed,
) -> pd.DataFrame:
    """Copy of ``frame`` with ``heldout``; all planets of a host stay together."""
    hosts = sorted(frame.hostname.unique(), key=lambda h: _digest(h, seed))
    held = set(hosts[: math.ceil(fraction * len(hosts))])
    return frame.assign(heldout=frame.hostname.isin(held))


def match_controls(
    bench: pd.DataFrame, pool: pd.DataFrame, keys: list[str]
) -> pd.DataFrame:
    """Greedy nearest neighbour in log(keys) at identical cadence, without reuse."""
    scale = {
        k: max(float(np.nanstd(np.log10(pool[k].clip(lower=1e-6)))), 0.1) for k in keys
    }
    used: set = set()
    rows = []
    for _, target in bench.iterrows():
        options = pool[(pool.exptime == target.exptime) & ~pool.name.isin(used)]
        if options.empty:
            rows.append({"benchmark": target["name"], "control": None, "distance": np.nan})
            continue
        dist = sum(
            (
                (np.log10(options[k].clip(lower=1e-6)) - np.log10(max(target[k], 1e-6)))
                / scale[k]
            ).fillna(3.0)
            ** 2
            for k in keys
        )
        best = options.loc[dist.idxmin(), "name"]
        used.add(best)
        rows.append(
            {"benchmark": target["name"], "control": best, "distance": float(dist.min() ** 0.5)}
        )
    return pd.DataFrame(rows)
