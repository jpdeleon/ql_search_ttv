"""Time the four priority signals from the gallery's young (<100 Myr) search.

For each star and each available reduction: refine the gallery ephemeris, time
and vet it, then make difference images. Writes to ``results/young100/``.
Run from the checkout:

    PYTHONPATH="$PWD" scripts/limits.sh 4 .venv/bin/python scripts/time_young100.py
"""

from __future__ import annotations

import logging

from ttvsurvey import lightcurves as lcm  # sets the thread limits before numpy
from ttvsurvey.limits import lower_priority

import numpy as np
import pandas as pd

from ttvsurvey.config import BTJD_OFFSET, GALLERY_DIR, RESULTS_DIR, ROOT
from ttvsurvey.downloads import with_backoff
from ttvsurvey.step_blends import difference_offsets
from ttvsurvey.step_timing import AUTHOR_ORDER
from ttvsurvey.timing import Ephem
from ttvsurvey.young_timing import analyse

LOG = logging.getLogger("young100")
OUT = RESULTS_DIR / "young100"
RANKING = GALLERY_DIR / "Perren2023" / "young100_candidate_ranking.csv"
PRIORITY_RANKS = (1, 2, 3, 4)


def time_star(item, rows: list[dict]) -> Ephem | None:
    """Time every reduction of one star; returns the ephemeris for imaging."""
    tic = int(item.tic)
    start = Ephem(item.trial_period_days, item.epoch_btjd, item.duration_hours / 24)
    best: Ephem | None = None
    # One request at a time: well inside the per-service limit.
    for author in AUTHOR_ORDER:
        try:
            lc = lcm.fetch(tic, author)
            if lc is None:
                LOG.info("TIC %s has no %s light curve", tic, author)
                continue
            row = analyse(tic, author, lc, start, OUT)
            rows.append(row)
            if author == "QLP" or best is None:
                best = Ephem(row["period"], row["t0_bjd"] - BTJD_OFFSET, row["duration_h"] / 24)
            LOG.info("TIC %s %s P=%.6f n=%s", tic, author, row["period"], row["n_timed"])
        except Exception as error:  # record and continue with the next reduction
            LOG.exception("TIC %s %s failed", tic, author)
            rows.append({"tic_id": tic, "author": author, "flags": f"failed: {error}"})
    return best


def image_star(item, ephem: Ephem) -> dict:
    tic = int(item.tic)
    try:
        members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
        star = members[members.gaia_dr3_id.astype(str) == str(item.gaia_dr3_filename_id)].iloc[0]
        offsets = with_backoff(lambda: difference_offsets(tic, star.ra, star.dec, ephem))
        return {
            "tic_id": tic,
            "n_sectors": len(offsets),
            "offset_median_arcsec": float(np.median(offsets)) if offsets else np.nan,
            "offsets_arcsec": " ".join(f"{x:.1f}" for x in offsets),
        }
    except Exception as error:
        LOG.exception("TIC %s difference image failed", tic)
        return {"tic_id": tic, "offsets_arcsec": f"failed: {error}"}


def main() -> None:
    lower_priority()
    OUT.mkdir(parents=True, exist_ok=True)
    ranking = pd.read_csv(RANKING)
    rows: list[dict] = []
    blends: list[dict] = []
    for item in ranking[ranking["rank"].isin(PRIORITY_RANKS)].itertuples():
        best = time_star(item, rows)
        pd.DataFrame(rows).to_csv(OUT / "timing.csv", index=False)
        if best is not None:
            blends.append(image_star(item, best))
            pd.DataFrame(blends).to_csv(OUT / "difference_images.csv", index=False)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    main()
