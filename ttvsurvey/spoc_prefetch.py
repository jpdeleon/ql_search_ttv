"""Resolve missing SPOC products from cached sector manifests and prefetch serially."""
import argparse
import hashlib
from pathlib import Path
import re

from astropy.io import fits
import pandas as pd
import requests

from ttvsurvey.config import ROOT, USER_AGENT
from ttvsurvey.downloads import with_backoff
from ttvsurvey.pilot import LIGHTKURVE_CACHE
from ttvsurvey.stitched_search import OUTPUT

CACHE = ROOT / "cache" / "spoc_prefetch"
SECTOR_URL = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
FILE_URL = "https://mast.stsci.edu/api/v0.1/Download/file"
FILENAME = re.compile(r"tess\d+-s(\d+)-(\d+)-\d+-s_lc\.fits\b")


def manifest(sector, session):
    path = CACHE / "manifests" / f"S{sector:03d}.txt"
    if not path.exists():
        def fetch():
            response = session.get(SECTOR_URL.format(sector), timeout=60)
            response.raise_for_status()
            return response.text
        content = with_backoff(fetch)
        if not FILENAME.search(content):
            raise ValueError(f"No standard SPOC filenames in sector {sector} manifest")
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(content)
        tmp.replace(path)
    return {str(int(m[2])): m[0] for m in FILENAME.finditer(path.read_text()) if int(m[1]) == sector}


def published_availability(table):
    """Mark missing sectors absent only when a cached official list excludes that TIC."""
    status = pd.Series("cached", index=table.index)
    missing = table[table["product"].isna()]
    status.loc[missing.index] = "pending"
    for sector, rows in missing.groupby("sector"):
        if (CACHE / "manifests" / f"S{sector:03d}.txt").is_file():
            listed = manifest(int(sector), None)
            if not listed:
                raise ValueError(f"Empty official product list for sector {sector}")
            absent = ~rows.tic_id.isin(listed)
            status.loc[rows.index[absent]] = "absent_from_sector_manifest"
    return status


def retrieve(name, tic, sector, session):
    path = CACHE / "products" / name
    shared = LIGHTKURVE_CACHE / "TESS" / name.removesuffix("_lc.fits") / name
    if path.is_file() or shared.is_file():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    def download():
        with session.get(FILE_URL, params={"uri": "mast:TESS/product/" + name},
                         stream=True, timeout=(30, 120)) as response:
            response.raise_for_status()
            archive_hash = response.headers.get("ETag", "").strip('"').lower()
            digest = hashlib.md5()
            with tmp.open("wb") as out:
                for chunk in response.iter_content(1024*1024):
                    digest.update(chunk)
                    out.write(chunk)
        has_md5 = bool(re.fullmatch(r"[0-9a-f]{32}", archive_hash))
        if has_md5 and digest.hexdigest() != archive_hash:
            raise ValueError(f"Archive MD5 mismatch in {name}")
        with fits.open(tmp) as hdus:
            if int(hdus[0].header["TICID"]) != int(tic) or int(hdus[0].header["SECTOR"]) != sector:
                raise ValueError(f"Unexpected target or sector in {name}")
            # Some archived sectors have invalid FITS header checksums in the
            # delivered file. The archive MD5 verifies the complete file bytes.
            bad_checksum = not has_md5 and any(h.verify_checksum() == 0 or h.verify_datasum() == 0 for h in hdus)
            if not len(hdus[1].data) or bad_checksum:
                raise ValueError(f"Incomplete light curve in {name}")
        tmp.replace(path)
    try:
        with_backoff(download)
    finally:
        tmp.unlink(missing_ok=True)


def run(table_path, fetch):
    table = pd.read_csv(table_path, dtype={"tic_id": str})
    plan_path = table_path.parent / "spoc_download_plan.csv"
    plan = table.rename(columns={"product": "archive_product"}).copy()
    plan["resolution"] = "cached"
    plan.loc[plan.archive_product.isna(), "resolution"] = "pending"

    def save_plan():
        tmp = plan_path.with_suffix(".tmp")
        plan.to_csv(tmp, index=False)
        tmp.replace(plan_path)

    with requests.Session() as session:
        session.headers["User-Agent"] = USER_AGENT
        for sector, targets in table[table["product"].isna()].groupby("sector"):
            names = manifest(int(sector), session)
            for row in targets.itertuples():
                name = names.get(row.tic_id, "")
                plan.at[row.Index, "archive_product"] = name
                plan.at[row.Index, "resolution"] = "resolved" if name else "absent_from_sector_manifest"
                if fetch and name:
                    retrieve(name, row.tic_id, int(sector), session)
                    table.at[row.Index, "product"] = name
                    plan.at[row.Index, "resolution"] = "cached"
            if fetch:
                tmp = table_path.with_suffix(".tmp")
                table.to_csv(tmp, index=False)
                tmp.replace(table_path)
            save_plan()
    save_plan()
    print(plan.resolution.value_counts().to_dict())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--products", type=Path, default=OUTPUT / "spoc_products.csv")
    args = parser.parse_args()
    run(args.products, args.fetch)
