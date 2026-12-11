"""Measure full-frame control covariates from published QLP products."""

import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd
from astropy.io import fits

from ttvsurvey.config import CATALOG_DIR, RESULTS_DIR, ROOT
from ttvsurvey.ffi_search import fetch, product
from ttvsurvey.signals import clean_tic

OUT = RESULTS_DIR / "observed_controls"


def measure(path, tic, sector, ephems):
    with fits.open(path, memmap=True) as hdus:
        if int(hdus[0].header["TICID"]) != int(tic) or int(hdus[0].header["SECTOR"]) != sector:
            raise ValueError(f"Unexpected target or sector in {path}")
        table, header = hdus[1].data, hdus[1].header
        if header["TIMESYS"].strip() != "TDB" or header["TIMEUNIT"].strip() != "d":
            raise ValueError(f"Unexpected time standard in {path}")
        t = table["TIME"] + header["BJDREFI"] + header.get("BJDREFF",0)
        flux = table["SAP_FLUX"]
        use = (table["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(flux)
        for period, epoch, hours in ephems:
            if np.isfinite([period,epoch,hours]).all() and period > 0 and hours > 0:
                use &= np.abs((t-epoch+period/2)%period - period/2) > hours/24
        cadence = int(round(header["TIMEDEL"] * 86400))
        if use.sum()<100 or np.median(flux[use])<=0:
            return cadence, int(use.sum()), None
        normalized = flux[use] / np.median(flux[use])
        return cadence, int(use.sum()), float(np.diff(np.percentile(normalized,[5,95]))[0]*1000)


def available_sectors(catalog):
    """Find every listed full-frame product for the current two-minute coverage gaps."""
    matches = pd.read_csv(OUT/"controls.csv")
    gaps = matches.loc[matches.match_status.eq("no measured 120s sector"), "benchmark"]
    missing = catalog[catalog.pl_name.isin(gaps)][["pl_name","tic_id"]]
    names = missing.groupby("tic_id").pl_name.agg(list)
    inventory = json.loads((RESULTS_DIR/"discovery_coverage/ffi_summary.json").read_text())
    if inventory["lists_completed"] != inventory["lists_published"]:
        raise ValueError("Incomplete FFI inventory")
    cache = ROOT/"cache/ffi_lists"
    with NamedTemporaryFile("w") as ids:
        for tic in names.index:
            print(f"{int(tic):016d},",file=ids)
        ids.flush()
        if len(names):
            proc = subprocess.run(["rg","--no-config","--threads","1","-F","-f",ids.name,"--with-filename",
                "--glob","s[0-9][0-9][0-9][0-9].csv",str(cache/"qlp"),str(cache/"tess-spoc")],
                text=True,capture_output=True)
            if proc.returncode not in (0,1):
                raise OSError(proc.stderr)
            lines = proc.stdout.splitlines()
        else:
            lines = []
    rows = []
    for line in lines:
        file, data = line.split(":",1)
        tic = str(int(data.split(",",1)[0]))
        for planet in names.get(tic,[]):
            rows.append((planet,tic,Path(file).parent.name,int(Path(file).stem[1:])))
    table = pd.DataFrame(sorted(rows),columns=["benchmark","tic_id","pipeline","sector"])
    table.to_csv(OUT/"ffi_available_sectors.csv",index=False)
    return table


def benchmark_measurements():
    catalog = pd.read_csv(CATALOG_DIR / "nexsci_transiting_all.csv")
    catalog["tic_id"] = catalog.tic_id.map(clean_tic)
    ephems = {tic:g[["pl_orbper","pl_tranmid","pl_trandur"]].values for tic,g in catalog.groupby("tic_id")}
    sectors = available_sectors(catalog)
    rows = []
    for row in sectors[sectors.pipeline.eq("qlp")].itertuples():
        path,url = product(row.tic_id, row.sector, row.pipeline)
        fetch(path,url,row.tic_id,row.sector)
        cadence,n,span = measure(path,row.tic_id,row.sector,ephems[row.tic_id])
        rows.append(dict(benchmark=row.benchmark,tic_id=row.tic_id,sector=row.sector,pipeline=row.pipeline,
                         cadence_s=cadence, flux_column="SAP_FLUX", usable_points=n, range_ppt=span, product=path.name))
    out = OUT/"ffi_benchmark_measurements.csv"
    tmp = out.with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp,index=False)
    tmp.replace(out)
    print(pd.DataFrame(rows).groupby(["benchmark","cadence_s"]).agg(sectors=("sector","nunique"),
                                                                  range_ppt=("range_ppt","median")))


if __name__=="__main__":
    benchmark_measurements()
