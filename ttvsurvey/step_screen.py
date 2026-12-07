"""Screen the gallery's young (<100 Myr) search for new TTV candidates.

Three stages, each writing under ``results/young100/``:

    repeat    local only: which stars show one period in several sectors?
    position  difference images (TESScut): is the dimming on the target?
    time      stitched light curves: time and vet the on-target signals

Run from the checkout, e.g.
``scripts/limits.sh 16 .venv/bin/python -m ttvsurvey.step_screen repeat --workers 16``.
"""

from __future__ import annotations

import argparse
import logging
import os
import re
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from ttvsurvey import lightcurves as lcm
from ttvsurvey.blends import centroid_offset
from ttvsurvey.config import GALLERY_DIR, RESULTS_DIR, ROOT, WAKAI_DIR
from ttvsurvey.downloads import with_backoff
from ttvsurvey.limits import init_worker, lower_priority, worker_count
from ttvsurvey.screen import classify_position, passes_repeat, summarize_star

LOG = logging.getLogger(__name__)
SEARCH = GALLERY_DIR / "Perren2023" / "young100_qlp_notch"
OUT = RESULTS_DIR / "young100"
PRODUCT_NAME = re.compile(r"GaiaDR3(\d+)_s(\d+)_.*_tls\.h5$")  # skips combined "sall"
IMAGES_PER_STAR = 3
CUTOUT = 11
CUTOUT_DIR = ROOT / "cache" / "tesscut"
CENTRE_TOLERANCE = 1.5  # pixels between the target and the cutout centre
PIXEL_ARCSEC = 21.0
TIMING_AUTHORS = ("QLP", "TESS-SPOC", "SPOC")


def read_product(path: str) -> dict | None:
    """The fields the screen needs from one saved search; None if unreadable."""
    from quicklook import h5io

    gaia, sector = PRODUCT_NAME.search(path).groups()
    try:
        d = h5io.load(path)
        return {
            "gaia_dr3_id": gaia,
            "sector": int(sector),
            "tic_id": int(d["ticid"]),
            "period": float(d["period"]),
            "t0": float(d["T0"]),
            "duration": float(d["duration"]),
            "sde": float(d["SDE"]),
            "depth_ppt": float(d["depth_ppt"]),
            "odd_even": float(d.get("odd_even_mismatch", np.nan)),
            "prot": float(d.get("Prot_ls", np.nan)),
        }
    except Exception as error:  # noqa: BLE001 - one bad file must not stop the screen
        LOG.warning("%s unreadable: %s", path, error)
        return None


def known_tics() -> set[int]:
    """TICs already listed as a TOI or CTOI."""
    found: set[int] = set()
    for name in ("TOIs.csv", "CTOIs.csv"):
        table = pd.read_csv(WAKAI_DIR / name, comment="#", low_memory=False)
        column = next(c for c in table if c.lower().replace(" ", "") in ("tic", "ticid"))
        found |= set(table[column].dropna().astype(int))
    return found


def repeat(workers: int) -> None:
    """Stage 1: group saved searches by star and keep repeating periods."""
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [str(p) for p in sorted(SEARCH.glob("*/*_tls.h5")) if PRODUCT_NAME.search(p.name)]
    with ProcessPoolExecutor(max_workers=worker_count(workers), initializer=init_worker) as pool:
        rows = [r for r in pool.map(read_product, paths, chunksize=20) if r]
    products = pd.DataFrame(rows)
    products.to_csv(OUT / "screen_products.csv", index=False)
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    members = members.assign(gaia_dr3_id=members.gaia_dr3_id.astype(str)).drop_duplicates("gaia_dr3_id")
    known = known_tics()
    stars = []
    for gaia, group in products.groupby("gaia_dr3_id"):
        summary = summarize_star(group.to_dict("records"))
        tic = int(group.tic_id.iloc[0])
        matched = summary.pop("ephemerides")
        prot = float(np.nanmedian(group.prot)) if group.prot.notna().any() else np.nan
        stars.append(
            {
                "gaia_dr3_id": gaia,
                "tic_id": tic,
                **summary,
                "match_sectors": " ".join(map(str, summary["match_sectors"])),
                "duration": float(np.median([m["duration"] for m in matched])) if matched else np.nan,
                "t0": matched[0]["t0"] if matched else np.nan,
                "depth_ppt": float(np.median([m["depth_ppt"] for m in matched])) if matched else np.nan,
                "odd_even": float(np.nanmedian([m["odd_even"] for m in matched])) if matched else np.nan,
                "prot": prot,
                "known_toi_ctoi": tic in known,
                "repeats": passes_repeat(summary),
            }
        )
    table = pd.DataFrame(stars).merge(
        members[["gaia_dr3_id", "cluster", "age_myr", "probability", "ra", "dec"]],
        on="gaia_dr3_id",
        how="left",
    )
    table.to_csv(OUT / "screen_repeat.csv", index=False)
    LOG.info(
        "%d files, %d stars, %d with >=3 sectors, %d repeat, %d of those new members",
        len(paths),
        len(table),
        int((table.n_sectors >= 3).sum()),
        int(table.repeats.sum()),
        int((table.repeats & ~table.known_toi_ctoi & table.ra.notna()).sum()),
    )


def check_centred(x: float, y: float) -> None:
    """Refuse a cutout that is not centred on the requested position."""
    centre = (CUTOUT - 1) / 2
    if not np.hypot(x - centre, y - centre) <= CENTRE_TOLERANCE:
        raise ValueError(f"cutout is not centred on the target: pixel ({x:.1f}, {y:.1f})")


def image_offset(ra: float, dec: float, product) -> float:
    """Offset (arcsec) of the dimming source in one sector's full-frame cutout."""
    import lightkurve as lk

    search = with_backoff(lambda: lk.search_tesscut(f"{ra} {dec}", sector=int(product.sector)))
    if not len(search):
        return np.nan
    CUTOUT_DIR.mkdir(parents=True, exist_ok=True)
    tpf = with_backoff(
        lambda: search[0].download(cutout_size=CUTOUT, download_dir=str(CUTOUT_DIR))
    )
    time = np.asarray(tpf.time.value, float)
    phase = (time - product.t0 + product.period / 2) % product.period - product.period / 2
    x, y = tpf.wcs.all_world2pix(ra, dec, 0)
    check_centred(float(x), float(y))
    pixels = centroid_offset(
        np.asarray(getattr(tpf.flux, "value", tpf.flux), float),
        np.abs(phase) < 0.4 * product.duration,
        (np.abs(phase) > product.duration) & (np.abs(phase) < 3 * product.duration),
        (float(x), float(y)),
    )
    return pixels * PIXEL_ARCSEC


def locate(star, products: pd.DataFrame) -> dict:
    """Difference images for the strongest matching sectors, each at its own ephemeris."""
    own = products[(products.gaia_dr3_id == star.gaia_dr3_id)]
    own = own[np.abs(own.period / star.period - 1) < 0.01]
    best = own.sort_values("sde", ascending=False).drop_duplicates("sector").head(IMAGES_PER_STAR)
    record = {"gaia_dr3_id": star.gaia_dr3_id, "tic_id": star.tic_id}
    try:
        offsets = [image_offset(star.ra, star.dec, p) for p in best.itertuples()]
        return {
            **record,
            "offsets_arcsec": " ".join(f"{x:.1f}" for x in offsets),
            "position": classify_position(offsets),
        }
    except Exception as error:  # noqa: BLE001 - recorded and retried on the next run
        LOG.warning("TIC %s images failed: %s", star.tic_id, error)
        return {**record, "offsets_arcsec": "", "position": f"failed: {type(error).__name__}"}


def read_ids(name: str) -> pd.DataFrame:
    return pd.read_csv(OUT / name, dtype={"gaia_dr3_id": str})


def position() -> None:
    """Stage 2: one request at a time; finished stars are not repeated.

    Not threaded: concurrent TessCut downloads mix up each other's files.
    """
    stars = read_ids("screen_repeat.csv")
    stars = stars[stars.repeats & ~stars.known_toi_ctoi & stars.ra.notna()]
    products = read_ids("screen_products.csv")
    path = OUT / "screen_position.csv"
    done = []
    if path.exists():
        old = read_ids(path.name)
        done = old[~old.position.str.startswith("failed")].to_dict("records")
    finished = {r["gaia_dr3_id"] for r in done}
    todo = [s for s in stars.itertuples() if s.gaia_dr3_id not in finished]
    LOG.info("%d stars to locate, %d already done", len(todo), len(finished))
    for i, star in enumerate(todo, 1):
        done.append(locate(star, products))
        pd.DataFrame(done).to_csv(path, index=False)
        LOG.info("%d/%d TIC %s %s", i, len(todo), done[-1]["tic_id"], done[-1]["position"])


def time_one(star: dict) -> list[dict]:
    """Worker: time every cached reduction of one star. Never raises."""
    from ttvsurvey.timing import Ephem
    from ttvsurvey.young_timing import analyse

    rows = []
    start = Ephem(star["period"], star["t0"], star["duration"])
    for author in TIMING_AUTHORS:
        try:
            lc = lcm.fetch(star["tic_id"], author)
            if lc is not None:
                rows.append(analyse(star["tic_id"], author, lc, start, OUT / "screen_timing"))
        except Exception as error:  # noqa: BLE001
            LOG.warning("TIC %s %s failed: %s", star["tic_id"], author, error)
            rows.append({"tic_id": star["tic_id"], "author": author, "flags": f"failed: {error}"})
    return rows


def cache_only_worker() -> None:
    init_worker()
    os.environ[lcm.CACHE_ONLY] = "1"


def prefetch(tic: int) -> None:
    for author in TIMING_AUTHORS:
        try:
            lcm.fetch(tic, author)
        except Exception as error:  # noqa: BLE001 - the worker records it
            LOG.warning("TIC %s %s prefetch failed: %s", tic, author, error)


def time_signals(workers: int) -> None:
    """Stage 3: download one star at a time, then compute from the cache.

    Not threaded: concurrent lightkurve downloads fail on shared file handles.
    """
    stars = read_ids("screen_repeat.csv")
    located = read_ids("screen_position.csv")
    keep = located[located.position == "on_target"].gaia_dr3_id
    chosen = stars[stars.gaia_dr3_id.isin(keep)].to_dict("records")
    (OUT / "screen_timing").mkdir(parents=True, exist_ok=True)
    for star in chosen:
        prefetch(star["tic_id"])
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=worker_count(workers), initializer=cache_only_worker) as pool:
        futures = [pool.submit(time_one, s) for s in chosen]
        for i, future in enumerate(as_completed(futures), 1):
            rows.extend(future.result())
            pd.DataFrame(rows).to_csv(OUT / "screen_timing.csv", index=False)
            LOG.info("%d/%d timed", i, len(chosen))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("repeat", "position", "time"))
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    lower_priority()
    if args.stage == "repeat":
        repeat(args.workers)
    elif args.stage == "position":
        position()
    else:
        time_signals(args.workers)


if __name__ == "__main__":
    main()
