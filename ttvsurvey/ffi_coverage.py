"""Match published QLP and TESS-SPOC full-frame target lists to UCC DR3 members."""
import argparse
import json
import re
from urllib.parse import urljoin

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

from ttvsurvey.config import RESULTS_DIR, ROOT, USER_AGENT
from ttvsurvey.crossmatch import _unit, propagate
from ttvsurvey.downloads import with_backoff
from ttvsurvey.pilot import _searched_by_gallery, LISTS

CACHE = ROOT / "cache" / "ffi_lists"
OUT = RESULTS_DIR / "discovery_coverage"
CHORD = 2 * np.sin(np.deg2rad(2 / 3600) / 2)


def cached(url, path, session):
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix(".part")
        def fetch():
            with session.get(url, timeout=(20, 90), stream=True) as response:
                response.raise_for_status()
                with tmp.open("wb") as stream:
                    for chunk in response.iter_content(1024 * 1024):
                        stream.write(chunk)
        with_backoff(fetch)
        tmp.replace(path)
    return path


def match_sector(path, members, tree):
    rows = []
    for chunk in pd.read_csv(path, dtype={"#TIC_ID": str}, chunksize=100000):
        chunk = chunk.dropna(subset=["RA", "DEC", "#TIC_ID"])
        coords = _unit(chunk.RA, chunk.DEC)
        distance, idx = tree.query(coords, distance_upper_bound=CHORD, workers=1)
        valid = np.isfinite(distance)
        if valid.any():
            n = tree.query_ball_point(coords[valid], CHORD, return_length=True)
            rows.append(pd.DataFrame({
                "tic_id": chunk["#TIC_ID"].to_numpy()[valid],
                "gaia_dr3_id": members.gaia_dr3_id.to_numpy()[idx[valid]],
                "sep_arcsec": np.rad2deg(2 * np.arcsin(distance[valid] / 2)) * 3600,
                "n_competing": n - 1,
            }))
    cols = ["tic_id", "gaia_dr3_id", "sep_arcsec", "n_competing"]
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
    out["tic_id"] = out.tic_id.str.lstrip("0")
    return out


def summarize_inventory(observed, planned, completed, out):
    from ttvsurvey.sector_gp_vet import benchmark_hosts, recovery_hosts

    unique = observed.drop_duplicates("gaia_dr3_id")
    tics = set(observed.tic_id)
    recovery = recovery_hosts()
    summary = dict(lists_completed=completed, lists_published=planned,
                   host_sector_pipeline_rows=len(observed), unique_tics=int(observed.tic_id.nunique()),
                   recovery_tic_overlap=len(tics & recovery),
                   control_only_tic_overlap=len(tics & (benchmark_hosts() - recovery)),
                   ffi_only_unique_gaia=len(unique), under_100_myr=int(unique.age_myr.lt(100).sum()),
                   age_100_to_under_1000_myr=int(unique.age_myr.between(100,1000,inclusive="left").sum()),
                   possible_tic_aliases=int((observed.groupby("gaia_dr3_id").tic_id.nunique() > 1).sum()),
                   tics_with_conflicting_gaia=int((observed.groupby("tic_id").gaia_dr3_id.nunique()>1).sum()))
    if observed.duplicated(["tic_id","pipeline","sector"]).any():
        raise ValueError("Duplicated FFI product in the inventory")
    (out / "ffi_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary)


def run(limit=None):
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    members = members.sort_values("probability", ascending=False).drop_duplicates("gaia_dr3_id")
    members["gaia_dr3_id"] = members.gaia_dr3_id.astype(str)
    ra, dec = propagate(members.ra, members.dec, members.pmra, members.pmdec, -16)
    tree = cKDTree(_unit(ra, dec))
    known = pd.read_csv(RESULTS_DIR / "inventory_young.csv", dtype=str)
    excluded_gaia = _searched_by_gallery() | set(known.gaia_dr3_id)
    short = pd.read_csv(OUT / "hosts_under_1gyr.csv", dtype=str)
    excluded_gaia.update(short.gaia_dr3_id)
    excluded_tic = set(known.tic_id)
    for path in LISTS.glob("S*.csv"):
        excluded_tic.update(pd.read_csv(path, comment="#", usecols=["TICID"], dtype=str).TICID)
    tables = []
    planned = completed = 0
    with requests.Session() as session:
        session.headers["User-Agent"] = USER_AGENT
        for author in ("qlp", "tess-spoc"):
            url = "https://archive.stsci.edu/hlsp/" + author
            index = cached(url, CACHE / (author + ".html"), session)
            links = {urljoin(url, href) for href in re.findall(r'href="([^"]+)"', index.read_text())
                     if re.search(r"/target_lists/s\d{4}\.csv$", href)}
            if not links:
                raise ValueError(f"No target lists for {author}")
            planned += len(links)
            for link in sorted(links)[:limit]:
                filename = link.rsplit("/", 1)[1]
                sector = int(filename[1:5])
                output = CACHE / author / ("members_" + filename)
                if not output.exists():
                    path = cached(link, CACHE / author / filename, session)
                    table = match_sector(path, members, tree)
                    tmp = output.with_suffix(".tmp")
                    table.to_csv(tmp, index=False)
                    tmp.replace(output)
                frame = pd.read_csv(output, dtype={"tic_id":str, "gaia_dr3_id":str})
                keep = ~frame.tic_id.isin(excluded_tic) & ~frame.gaia_dr3_id.isin(excluded_gaia)
                tables.append(frame[keep].assign(pipeline=author, sector=sector))
                completed += 1
                print(author, sector, int(keep.sum()), flush=True)
    observed = pd.concat(tables, ignore_index=True)
    observed = observed.merge(members[["gaia_dr3_id","age_myr","cluster","probability"]], on="gaia_dr3_id", validate="many_to_one")
    out = OUT if limit is None else CACHE / "preview"
    out.mkdir(exist_ok=True)
    observed.to_csv(out / "ffi_host_sectors.csv", index=False)
    summarize_inventory(observed, planned, completed, out)


def spoc_gaps():
    """Find full-frame photometry for Gaia stars lacking any published 2-minute sector."""
    hosts = pd.read_csv(OUT / "stitched_hosts.csv", dtype={"tic_id":str, "gaia_dr3_id":str})
    missing = hosts.loc[hosts.no_published_product, ["tic_id", "gaia_dr3_id"]].rename(columns={"tic_id":"planned_tic"})
    inventory = json.loads((OUT / "ffi_summary.json").read_text())
    parts = []
    for pipeline in ("qlp", "tess-spoc"):
        for path in sorted((CACHE / pipeline).glob("members_s*.csv")):
            sector = int(path.stem.split("_s")[-1])
            parts.append(pd.read_csv(path, dtype={"tic_id":str, "gaia_dr3_id":str}).assign(pipeline=pipeline, sector=sector))
    if len(parts) != inventory["lists_published"]:
        raise ValueError("Build the complete published full-frame inventory first")
    full = pd.concat(parts, ignore_index=True)
    links = full.merge(missing, on="gaia_dr3_id", validate="many_to_one")
    multiplicity = full[full.tic_id.isin(links.tic_id)].groupby("tic_id").gaia_dr3_id.nunique()
    links["conflicting_gaia"] = links.tic_id.map(multiplicity).gt(1)
    links["tic_match"] = np.where(links.tic_id.eq(links.planned_tic), "exact", "positional_alternative")
    archive = pd.read_csv(ROOT / "data/published/tic_dispositions.csv", dtype={"tic_id": str, "parent_tic": str})
    parents = archive[archive.flag.eq("DUPLICATE")].rename(columns={"tic_id":"planned_tic", "parent_tic":"tic_id"})
    links = links.merge(parents[["planned_tic","tic_id","sector","source"]], how="left",
                        on=["planned_tic","tic_id","sector"], validate="many_to_one")
    links.loc[links.source.notna(), "tic_match"] = "verified_parent"
    # Keep separate inputs for the verified parents so the positional run remains reproducible.
    links[links.tic_match.eq("verified_parent")].to_csv(OUT / "ffi_verified_parent_sectors.csv", index=False)
    links.to_csv(OUT / "ffi_spoc_gap_associations.csv", index=False)
    usable = links[~links.conflicting_gaia]
    usable.to_csv(OUT / "ffi_spoc_gap_sectors.csv", index=False)
    print("Archive-gap hosts:", len(missing), "with full-frame products:", usable.gaia_dr3_id.nunique(),
          "products:", len(usable), "TIC/pipeline groups:", usable.groupby(["tic_id","pipeline"]).ngroups)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit-per-pipeline", type=int)
    parser.add_argument("--spoc-gaps", action="store_true")
    args = parser.parse_args()
    if args.spoc_gaps:
        spoc_gaps()
    else:
        run(args.limit_per_pipeline)
