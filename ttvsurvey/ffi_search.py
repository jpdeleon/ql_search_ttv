"""Search verified FFI products by host, pipeline and measured exposure."""
import argparse
import json
from functools import lru_cache
import re
from pathlib import Path

import lightkurve as lk
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from ttvsurvey.agol_rebenchmark import offline_worker
from ttvsurvey.config import ROOT, RESULTS_DIR
from ttvsurvey.downloads import with_backoff
from ttvsurvey.pilot import LIGHTKURVE_CACHE
from ttvsurvey.stitched_search import SEARCH_REVISION, search


@lru_cache(maxsize=1)
def qlp_versions():
    """Read the product version in each MAST sector's bulk-download link."""
    source = ROOT / "cache/ffi_lists/qlp.html"
    if not source.exists():
        frozen = pd.read_csv(ROOT / "data/published/qlp_sector_versions.csv")
        return frozen.set_index("sector", verify_integrity=True).version.to_dict()
    index = source.read_text()
    versions = {}
    for sector, version in re.findall(r"hlsp_qlp_tess_ffi_s(\d{4})_tess_(v\d+)_llc-fits\.sh", index):
        key = int(sector)
        if key in versions and versions[key] != version:
            raise ValueError(f"Ambiguous QLP version for sector {key}")
        versions[key] = version
    return versions


def product(tic, sector, pipeline):
    tid = f"{int(tic):016d}"
    s = f"s{sector:04d}"
    pieces = "/".join(tid[i:i+4] for i in range(0,16,4))
    if pipeline == "qlp":
        version = qlp_versions()[sector]
        name = f"hlsp_qlp_tess_ffi_{s}-{tid}_tess_{version}_llc.fits"
        relative = f"{s}/{pieces}/{name}"
    elif pipeline == "tess-spoc":
        name = f"hlsp_tess-spoc_tess_phot_{tid}-{s}_tess_v1_lc.fits"
        relative = f"{s}/target/{pieces}/{name}"
    else:
        raise ValueError(pipeline)
    shared = LIGHTKURVE_CACHE / "HLSP" / Path(name).stem / name
    path = ROOT / "cache" / "ffi_products" / pipeline / name
    return (shared if shared.is_file() else path), f"https://archive.stsci.edu/hlsps/{pipeline}/{relative}"


def fetch(path, url, tic, sector):
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    def download():
        with requests.get(url, stream=True, timeout=(20, 90)) as response:
            response.raise_for_status()
            with tmp.open("wb") as f:
                for chunk in response.iter_content(1024*1024):
                    f.write(chunk)
        with fits.open(tmp) as hdus:
            if int(hdus[0].header["TICID"]) != int(tic) or int(hdus[0].header["SECTOR"]) != sector:
                raise ValueError(f"Wrong photometry in {url}")
            if not len(hdus[1].data):
                raise ValueError(f"No cadences in {url}")
        tmp.replace(path)
    try:
        with_backoff(download)
    finally:
        tmp.unlink(missing_ok=True)


def run(tic, pipeline, manifest, prefetch):
    catalog = pd.read_csv(manifest, dtype={"tic_id":str, "gaia_dr3_id":str})
    matches = catalog[catalog.tic_id.eq(tic) & catalog.pipeline.eq(pipeline)].sort_values("sector")
    return run_group(tic, pipeline, matches, manifest, prefetch)


def run_group(tic, pipeline, matches, manifest, prefetch, output=None):
    if matches.empty or matches.gaia_dr3_id.nunique() != 1:
        raise ValueError("Expected one Gaia counterpart in the specified FFI manifest")
    if not prefetch:
        offline_worker()
    groups = {}
    for sector in matches.sector.unique():
        path, url = product(tic, sector, pipeline)
        if prefetch:
            fetch(path, url, tic, sector)
            continue
        lc = lk.read(path, quality_bitmask="default").remove_nans()
        if str(lc.meta["TICID"]) != tic or int(lc.meta["SECTOR"]) != sector or len(lc) < 100:
            raise ValueError(f"Unusable light curve in {path}")
        cadence = round(np.median(np.diff(lc.time.value)) * 86400)
        groups.setdefault(cadence, []).append((lc.normalize(), int(sector), path.name))
    results = []
    target = (output or RESULTS_DIR / "ffi_search") / f"TIC{tic}" / pipeline
    all_figures = target.resolve().is_relative_to(ROOT / "benchmarks")
    for cadence, items in groups.items():
        lcs, sectors, products = zip(*items)
        curve = lk.LightCurveCollection(lcs).stitch(corrector_func=None)
        curve.sort("time")
        folder = target / f"{cadence}s"
        folder.mkdir(parents=True, exist_ok=True)
        saved = folder/"blind.json"
        if saved.exists():
            prior = json.loads(saved.read_text())
            if (prior.get("status") == "ok" and prior.get("quicklook_revision") == SEARCH_REVISION
                    and prior.get("gaia_dr3_id") == matches.gaia_dr3_id.iloc[0]
                    and prior.get("products") == list(products)
                    and (not all_figures or (prior.get("all_figures_requested") and prior.get("figures")))
                    and all((folder/f).is_file() for f in prior.get("figures", []))):
                results.append(prior)
                continue
        row = dict(tic_id=tic, gaia_dr3_id=matches.gaia_dr3_id.iloc[0], pipeline=pipeline,
                   sectors=sectors, products=products, cadence_s=cadence, manifest=str(manifest))
        try:
            from tempfile import TemporaryDirectory
            with TemporaryDirectory(dir=folder) as temp:
                row.update(search(tic, curve, sectors, Path(temp) / "blind", pipeline.upper(), cadence,
                                  all_figures=all_figures))
                for name in ("blind_ttv.png", "blind_ttv_transits.png", "blind_river.png","blind_tls.png"):
                    fresh = Path(temp) / name
                    if fresh.exists():
                        fresh.replace(folder / name)
                    else:
                        (folder / name).unlink(missing_ok=True)
            row["status"] = "ok"
        except Exception as error:
            row.update(status="failed", error=str(error))
        tmp = folder / "blind.tmp"
        tmp.write_text(json.dumps(row, indent=2) + "\n")
        tmp.replace(folder / "blind.json")
        print(tic, pipeline, cadence, row["status"])
        results.append(row)
    if groups and all(row["status"] == "ok" for row in results):
        for old in target.glob("*s"):
            if old.is_symlink() or not old.is_dir() or not re.fullmatch(r"\d+s",old.name):
                continue
            if int(old.name[:-1]) in groups:
                continue
            for name in ("blind.json","blind_river.png","blind_ttv.png","blind_ttv_transits.png","blind_tls.png"):
                (old/name).unlink(missing_ok=True)
            if not any(old.iterdir()):
                old.rmdir()
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tic")
    parser.add_argument("pipeline", choices=["qlp","tess-spoc"])
    parser.add_argument("--manifest", type=Path, default=RESULTS_DIR / "discovery_coverage" / "ffi_host_sectors.csv")
    parser.add_argument("--prefetch", action="store_true")
    args = parser.parse_args()
    run(args.tic, args.pipeline, args.manifest, args.prefetch)
