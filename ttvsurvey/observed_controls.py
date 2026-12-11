"""Match catalog controls using measured TESS coverage and stellar variability.

Uses cached SPOC light curves. A missing observation stays missing. The coverage
table records the sample on which a measured match is possible.
"""
from pathlib import Path
import argparse
import csv
import json
import re

from astropy.io import fits
import numpy as np
import pandas as pd

from ttvsurvey.config import CATALOG_DIR, RESULTS_DIR, ROOT, WAKAI_DIR
from ttvsurvey.pilot import LIGHTKURVE_CACHE, LISTS
from ttvsurvey.samples import match_controls
from ttvsurvey.signals import clean_tic


def measure(path, ephems):
    """Per-sector 5–95% flux range after masking catalog transits."""
    with fits.open(path, memmap=True) as hdus:
        data = hdus[1].data
        t = np.asarray(data["TIME"], float)
        flux = np.asarray(data["PDCSAP_FLUX"], float)
        mask = (data["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(flux)
        for period, epoch, hours in ephems:
            if np.isfinite([period, epoch, hours]).all() and period > 0 and hours > 0:
                phase = (t - (epoch - 2457000) + period / 2) % period - period / 2
                mask &= np.abs(phase) > hours / 24
        if mask.sum() < 100 or np.median(flux[mask]) <= 0:
            return None
        f = flux[mask] / np.median(flux[mask])
        cadence = round(np.median(np.diff(t[mask])) * 86400)
        if cadence != 120:
            return None
        return np.diff(np.percentile(f, [5, 95])).item()*1000


def main(from_sectors=False):
    out = RESULTS_DIR / "observed_controls"
    out.mkdir(exist_ok=True)
    catalog = pd.read_csv(CATALOG_DIR / "nexsci_transiting_all.csv")
    catalog["tic_id"] = catalog.tic_id.map(clean_tic)
    if from_sectors:
        match_measured(catalog, pd.read_csv(out / "sectors.csv", dtype={"tic_id": str}), out)
        return
    ephems = {tic: group[["pl_orbper","pl_tranmid","pl_trandur"]].values
              for tic,group in catalog.groupby("tic_id") if tic}
    by_sector = {}
    for folder in sorted((LIGHTKURVE_CACHE / "TESS").iterdir()):
        m = re.fullmatch(r"tess\d+-s(\d+)-(\d+)-\d+-s",folder.name)
        if m:
            tic = str(int(m[2]))
            product = folder / (folder.name + "_lc.fits")
            if tic in ephems and product.is_file():
                by_sector[tic,int(m[1])] = product
    checkpoint = out / "measurements.csv"
    previous = {}
    if checkpoint.exists():
        with checkpoint.open(newline="") as stream:
            for row in csv.DictReader(stream):
                previous[row["tic_id"], int(row["sector"])] = row
    with checkpoint.open("a", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["tic_id", "sector", "size", "mtime_ns", "range_ppt", "status"])
        if stream.tell() == 0:
            writer.writeheader()
        values = []
        for key, path in by_sector.items():
            tic, sector = key
            stat = path.stat()
            row = previous.get(key, {})
            if (row.get("size"), row.get("mtime_ns")) != (str(stat.st_size), str(stat.st_mtime_ns)):
                try:
                    value = measure(path, ephems[tic])
                    status = "ok" if value is not None else "insufficient_120s_data"
                except (OSError, ValueError, KeyError) as error:
                    value, status = None, str(error)
                row = dict(tic_id=tic, sector=sector, size=stat.st_size, mtime_ns=stat.st_mtime_ns,
                           range_ppt=value, status=status)
                writer.writerow(row)
                stream.flush()
            if row["status"] == "ok":
                values.append((tic, sector, float(row["range_ppt"])))
    sectors = pd.DataFrame(values,columns=["tic_id","sector","range_ppt"])
    sectors.to_csv(out / "sectors.csv",index=False)
    match_measured(catalog, sectors, out)


def measured_depths(catalog):
    """Supplement missing composite depths with period-matched ExoFOP measurements."""
    result = catalog.copy()
    result["depth_ppm"] = result.pl_trandep * 1e4
    result["depth_source"] = result.depth_ppm.notna().map({True:"NASA pscomppars",False:""})
    result["depth_err_ppm"] = np.nan
    schemas = [("TOIs.csv", "TOI", "Depth (ppm)", "Depth (ppm) err"),
               ("CTOIs.csv", "CTOI", "Depth ppm", "Depth ppm Error")]
    for name, label, depth, error in schemas:
        observations = pd.read_csv(WAKAI_DIR / name, dtype={"TIC ID":str})
        status = observations["TFOPWG Disposition"].fillna(
            observations["User Disposition" if label == "CTOI" else "TESS Disposition"])
        good = observations[observations[depth].gt(0) & observations[error].gt(0)
                            & ~status.isin(["FP","FA"])]
        matches = result[result.depth_ppm.isna()].merge(good, left_on="tic_id", right_on="TIC ID")
        fits = matches[(matches["Period (days)"]/matches.pl_orbper - 1).abs().lt(0.005)]
        fits = fits[~fits.pl_name.duplicated(keep=False) & ~fits[label].duplicated(keep=False)]
        for _, row in fits.iterrows():
            take = result.pl_name.eq(row.pl_name)
            result.loc[take, ["depth_ppm", "depth_err_ppm", "depth_source"]] = [
                row[depth], row[error], f"ExoFOP {label}-{row[label]:.2f}"]
    papers = pd.read_csv(ROOT / "data/published/control_depths.csv", dtype={"tic_id":str})
    for row in papers.itertuples():
        take = result.pl_name.eq(row.pl_name) & result.tic_id.eq(row.tic_id) & result.depth_ppm.isna()
        result.loc[take, ["depth_ppm", "depth_err_ppm", "depth_source"]] = [
            row.depth_ppm, row.depth_err_ppm, f"{row.bandpass} {row.reference}"]
    return result


def match_measured(catalog, sectors, out):
    from ttvsurvey.sector_gp_vet import recovery_hosts

    hosts = sectors.groupby("tic_id").agg(n_cached_sectors=("sector","nunique"),range_ppt=("range_ppt","median"))
    listed = {}
    for path in sorted(LISTS.glob("S*.csv")):
        tics = pd.read_csv(path, comment="#", usecols=["TICID"], dtype=str).TICID
        for tic in set(tics).intersection(hosts.index):
            listed.setdefault(tic, set()).add(int(path.stem[1:]))
    measured_sectors = sectors.groupby("tic_id").sector.agg(set)
    hosts["n_sectors"] = [len(listed.get(tic, set()) | measured_sectors[tic]) for tic in hosts.index]
    catalog = measured_depths(catalog)
    measured = catalog.join(hosts,on="tic_id").assign(name=catalog.pl_name,exptime=120)
    keys = ["depth_ppm","sy_tmag","pl_orbper","n_sectors","range_ppt"]
    measured = measured.dropna(subset=keys)
    positives = catalog[catalog.ttv_flag.eq(1)]
    pool = measured[measured.ttv_flag.eq(0) & ~measured.hostname.isin(positives.hostname)
                    & ~measured.tic_id.isin(recovery_hosts())]
    matched = match_controls(measured[measured.ttv_flag.eq(1)],pool,keys)
    names = measured.set_index("pl_name")
    for side in ("benchmark","control"):
        for key in ("tic_id","n_sectors","n_cached_sectors","range_ppt","exptime","depth_ppm","depth_err_ppm","depth_source","sy_tmag","pl_orbper"):
            matched[side+"_"+key] = matched[side].map(names[key])
    complete = positives[["pl_name"]].rename(columns={"pl_name":"benchmark"}).merge(matched,how="left",on="benchmark",validate="one_to_one")
    report(complete, catalog, sectors, pool, out)


def report(complete, catalog, sectors, pool, out):
    archive = catalog.set_index("pl_name")
    measured_tics = set(sectors.tic_id)
    reasons = []
    for item in complete.itertuples():
        fields = archive.loc[item.benchmark]
        missing = []
        if fields.tic_id not in measured_tics:
            missing.append("no measured 120s sector")
        for field in ("depth_ppm", "sy_tmag", "pl_orbper"):
            if pd.isna(fields[field]):
                missing.append("missing " + field)
        reasons.append("matched" if pd.notna(item.control) else ", ".join(missing) or "pool exhausted")
    complete["match_status"] = reasons
    complete.to_csv(out / "controls.csv", index=False)
    matched = complete.dropna(subset=["control"])
    summary = dict(positive_planets=len(complete), measured_eligible_positives=int(
        complete.match_status.isin(["matched", "pool exhausted"]).sum()),
        matched=len(matched), measured_pool=len(pool), observed_sectors=len(sectors),
        identical_sector_count=int(matched.benchmark_n_sectors.eq(matched.control_n_sectors).sum()),
        median_benchmark_to_control_variability=float((matched.benchmark_range_ppt/matched.control_range_ppt).median()),
        status_counts=complete.match_status.value_counts().to_dict(),
        coverage_basis="107 SPOC target lists plus measured 120s sectors; variability from usable cached PDCSAP")
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    (out / "README.md").write_text(
        "# Matching controls with measured two-minute SPOC photometry\n\n"
        f"Of {len(complete)} archive-flagged benchmark planets, {len(matched)} have measured control "
        f"matches on {matched.control_tic_id.nunique()} distinct control TICs. "
        f"The eligible pool contained {len(pool)} planets. Matching used transit depth, TESS magnitude, "
        "orbital period, observed sector count and measured flux variability.\n\n"
        f"{summary['identical_sector_count']}/{len(matched)} pairs have identical sector counts. "
        "The median benchmark-to-control variability ratio is "
        f"{summary['median_benchmark_to_control_variability']:.2f}. "
        "The matched controls therefore retain differences in coverage and variability.\n\n"
        "[All pair assignments and unmatched reasons](controls.csv) · [Counts](summary.json) · "
        "[Measured variability by sector](sectors.csv) · [Blind Quicklook control outcomes]"
        "(../../benchmarks/matched_controls/README.md)\n\n"
        "Reproduce the assignments with the cached catalog inputs and "
        "`scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.observed_controls --from-sectors`.\n")
    print(summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-sectors", action="store_true", help="Reuse the saved sector measurements")
    main(parser.parse_args().from_sectors)
