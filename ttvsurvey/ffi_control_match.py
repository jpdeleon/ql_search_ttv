"""Match full-frame benchmark controls with identical QLP sector coverage."""
import argparse
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd

from ttvsurvey.config import CATALOG_DIR, ROOT
from ttvsurvey.ffi_controls import OUT, measure
from ttvsurvey.ffi_search import fetch, product, qlp_versions
from ttvsurvey.observed_controls import measured_depths
from ttvsurvey.sector_gp_vet import benchmark_hosts
from ttvsurvey.signals import clean_tic


def catalog_and_coverage():
    cat = pd.read_csv(CATALOG_DIR/"nexsci_transiting_all.csv")
    cat["tic_id"] = cat.tic_id.map(clean_tic)
    cat = measured_depths(cat)
    cols = ["depth_ppm","sy_tmag","pl_orbper"]
    pool = cat[cat.ttv_flag.eq(0) & ~cat.tic_id.isin(benchmark_hosts(include_ffi_controls=False))
               & ~cat.hostname.isin(cat[cat.ttv_flag.eq(1)].hostname)].dropna(subset=cols)
    pool = pool[(pool[cols]>0).all(axis=1)]
    benchmark = pd.read_csv(OUT/"ffi_benchmark_measurements.csv",dtype={"tic_id":str})
    sector_lists = ROOT/"cache/ffi_lists/qlp"
    tics = set(pool.tic_id) | set(benchmark.tic_id)
    if set(qlp_versions()) != {int(p.stem[1:]) for p in sector_lists.glob("s????.csv")}:
        raise ValueError("Incomplete QLP sector inventory")
    with NamedTemporaryFile("w") as ids:
        for tic in sorted(tics - {""}):
            print(f"{int(tic):016d},",file=ids)
        ids.flush()
        cmd = ["rg","--no-config","--threads","1","-F","-f",ids.name,"--with-filename",
               "--glob","s[0-9][0-9][0-9][0-9].csv",str(sector_lists)]
        hits = subprocess.run(cmd,capture_output=True,text=True,check=True)
    coverage = {}
    for line in hits.stdout.splitlines():
        path, fields = line.split(":",1)
        tic = str(int(fields.split(",",1)[0]))
        if tic in tics:
            coverage.setdefault(tic,set()).add(int(Path(path).stem[1:]))
    return cat,pool,benchmark,coverage


def shortlist(cat,pool,benchmark,coverage):
    rows = []
    for name, data in benchmark.groupby("benchmark"):
        target = cat[cat.pl_name.eq(name)].iloc[0]
        sectors = set(data.sector)
        if coverage[target.tic_id] != sectors:
            raise ValueError(f"Missing benchmark photometry for {name}")
        choices = pool[pool.tic_id.map(lambda t: coverage.get(t) == sectors)].copy()
        # Rank follow-up downloads by catalog observables before measuring variability.
        ks = ["depth_ppm","pl_orbper","sy_tmag"]
        scale = np.log10(pool[ks]).std().clip(lower=0.1)
        diffs = np.log10(choices[ks].div(target[ks].astype(float))).div(scale)
        choices["catalog_distance"] = np.sqrt(diffs.pow(2).sum(axis=1))
        choices = choices.sort_values(["catalog_distance","pl_name"])
        for c in choices.itertuples():
            rows.append(dict(benchmark=name,control=c.pl_name,tic_id=c.tic_id,
                             sectors=",".join(map(str,sorted(sectors))),catalog_distance=c.catalog_distance))
    return pd.DataFrame(rows,columns=["benchmark","control","tic_id","sectors","catalog_distance"])


def measure_options(cat, options, benchmarks):
    ephems = {tic:g[["pl_orbper","pl_tranmid","pl_trandur"]].values for tic,g in cat.groupby("tic_id")}
    measurements = {}
    candidates = []
    for row in options.itertuples():
        for sector in map(int,row.sectors.split(",")):
            key = (row.tic_id,sector)
            if key in measurements:
                continue
            path,url = product(row.tic_id,sector,"qlp")
            fetch(path,url,row.tic_id,sector)
            cadence,n,span = measure(path,row.tic_id,sector,ephems[row.tic_id])
            measurements[key] = dict(tic_id=row.tic_id,sector=sector,cadence_s=cadence,
                                     usable_points=n,range_ppt=span,product=path.name)
        data = pd.DataFrame([measurements[row.tic_id,int(s)] for s in row.sectors.split(",")])
        target = benchmarks[benchmarks.benchmark.eq(row.benchmark)]
        joined = target.merge(data,on=["sector","cadence_s"],validate="one_to_one")
        if len(joined)!=len(target) or joined[["range_ppt_x","range_ppt_y"]].isna().any().any():
            continue
        ranges = joined.groupby("cadence_s")[["range_ppt_x","range_ppt_y"]].median()
        # Each measured cadence group contributes equally. A factor-of-two
        # difference in the variability range is one unit in the distance.
        variability = np.log2(ranges.range_ppt_y / ranges.range_ppt_x)
        score = np.sqrt(row.catalog_distance**2 + variability.pow(2).mean())
        candidates.append(dict(benchmark=row.benchmark,control=row.control,control_tic_id=row.tic_id,
                               catalog_distance=row.catalog_distance,distance=score,
                               benchmark_variability_ppt=json.dumps(ranges.range_ppt_x.to_dict()),
                               control_variability_ppt=json.dumps(ranges.range_ppt_y.to_dict()),
                               sectors=row.sectors))
    pd.DataFrame(measurements.values()).to_csv(OUT/"ffi_control_measurements.csv",index=False)
    ranked = pd.DataFrame(candidates).sort_values(["benchmark","distance","control"])
    ranked.to_csv(OUT/"ffi_control_rankings.csv",index=False)
    selected = ranked.drop_duplicates("benchmark")
    selected.to_csv(OUT/"ffi_controls.csv",index=False)
    print(selected.to_string(index=False))


def summarize_blind(output):
    """Compare per-cadence blind hits to the intended planet and catalogued siblings."""
    from ttvsurvey.recovery import classify_period

    manifest = pd.read_csv(output/"manifest.csv", dtype={"tic_id":str})
    catalog = pd.read_csv(CATALOG_DIR/"nexsci_transiting_all.csv")
    catalog["tic_id"] = catalog.tic_id.map(clean_tic)
    rows = []
    for (tic, pipeline, name, role), group in manifest.groupby(["tic_id","pipeline","planet","role"]):
        siblings = catalog[catalog.tic_id.eq(tic)]
        target = siblings[siblings.pl_name.eq(name)].iloc[0]
        paths = sorted((output/f"TIC{tic}"/pipeline).glob("*s/blind.json"))
        covered = set()
        for path in paths:
            result = json.loads(path.read_text())
            secs = result["sectors"]
            if covered.intersection(secs):
                raise ValueError(f"Overlapping cadence groups for {name}")
            covered.update(secs)
            found = result.get("found_period", np.nan)
            other = [r.pl_name for r in siblings.itertuples() if r.pl_name != name
                     and classify_period(found,r.pl_orbper) == "P"]
            rows.append(dict(planet=name,role=role,tic_id=tic,cadence_s=result["cadence_s"],
                             sectors=",".join(map(str,secs)),status=result["status"],
                             catalog_period=target.pl_orbper,found_period=found,
                             period_class=classify_period(found,target.pl_orbper),
                             other_planets_at_found_period=", ".join(other),
                             timed=result.get("n_timed"),raw=result.get("raw_detected"),
                             vetted=result.get("vetted"),product=str(path.relative_to(output))))
        if covered != set(group.sector):
            raise ValueError(f"Incomplete cadence coverage for {name}")
    table = pd.DataFrame(rows)
    table.to_csv(output/"per_cadence_recovery.csv",index=False)
    lines = ["# Full-frame benchmark and matched control", "",
             "The benchmark and control were observed by QLP in the same nine sectors. "
             "Each blind search combines the sectors at one exposure time.", "",
             "| Planet | Exposure (s) | Catalog orbit (d) | Blind period (d) | Timed epochs | Raw flag | Vetted flag | Fit and figures |",
             "| --- | ---: | ---: | ---: | ---: | --- | --- | --- |"]
    for row in table.sort_values(["role", "cadence_s"]).itertuples():
        path = Path(row.product)
        data = json.loads((output / path).read_text())
        links = [f"[Fit]({path})"]
        for name in data.get("figures", []):
            figure = path.parent / name
            if not (output / figure).is_file():
                raise ValueError(f"Missing figure {figure}")
            links.append(f"[{name.removeprefix('blind_').removesuffix('.png')}]({figure})")
        lines.append(f"| {row.planet} | {row.cadence_s} | {row.catalog_period:.5f} | "
                     f"{row.found_period:.5f} | {row.timed} | {row.raw} | {row.vetted} | "
                     + " · ".join(links) + " |")
    lines.extend(["", "[Per-cadence outcomes](per_cadence_recovery.csv) · "
                  "[Control rankings](../../../results/observed_controls/ffi_control_rankings.csv) · "
                  "[Benchmark variability measurements](../../../results/observed_controls/ffi_benchmark_measurements.csv) · "
                  "[Control variability measurements](../../../results/observed_controls/ffi_control_measurements.csv)", ""])
    (output / "cadence_results.md").write_text("\n".join(lines))
    return table


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure",action="store_true")
    args=parser.parse_args()
    catalog,pool,benchmark,coverage=catalog_and_coverage()
    options=shortlist(catalog,pool,benchmark,coverage)
    options.to_csv(OUT/"ffi_exact_sector_options.csv",index=False)
    print(options.groupby("benchmark").size())
    if args.measure and not options.empty:
        measure_options(catalog,options,benchmark)
