"""Measure SAP and PDCSAP quality on the cached products of failed discovery fits."""
import argparse
import json

from astropy.io import fits
from lightkurve.utils import TessQualityFlags
import numpy as np
import pandas as pd

from ttvsurvey.stitched_search import LIGHTKURVE_CACHE, ROOT, RUN_OUTPUTS


def product_path(name):
    path = LIGHTKURVE_CACHE / "TESS" / name.removesuffix("_lc.fits") / name
    return path if path.is_file() else ROOT / "cache/spoc_prefetch/products" / name


def run():
    folder = RUN_OUTPUTS["discovery"]
    rows = []
    for result in sorted(folder.glob("TIC*/blind.json")):
        fit = json.loads(result.read_text())
        if fit["status"] != "failed" or "non-positive" not in fit.get("error", ""):
            continue
        if len(fit["products"]) != len(fit["sectors"]):
            raise ValueError(f"Product and sector counts differ in {result}")
        for name, sector in zip(fit["products"], fit["sectors"]):
            path = product_path(name)
            with fits.open(path, memmap=True) as product:
                header = product[0].header
                if str(header["TICID"]) != fit["tic_id"] or header["SECTOR"] != sector:
                    raise ValueError(f"Unexpected TIC or sector in {name}")
                data = product[1].data
                usable = np.isfinite(data["TIME"]) & TessQualityFlags.create_quality_mask(data["QUALITY"], "default")
                row = dict(tic_id=fit["tic_id"], sector=sector, product=name,
                           crowding=product[1].header.get("CROWDSAP"),
                           target_flux_fraction_captured=product[1].header.get("FLFRCSAP"))
                for key in ("PDCSAP_FLUX", "SAP_FLUX"):
                    flux = data[key][usable & np.isfinite(data[key])]
                    row[key.lower() + "_finite"] = len(flux)
                    row[key.lower() + "_nonpositive"] = int((flux <= 0).sum())
                rows.append(row)
    columns = ["tic_id", "sector", "product", "crowding", "target_flux_fraction_captured",
               "pdcsap_flux_finite", "pdcsap_flux_nonpositive", "sap_flux_finite", "sap_flux_nonpositive"]
    pd.DataFrame(rows, columns=columns).to_csv(folder / "positivity_failures_by_sector.csv", index=False)


def fit_sap(tic):
    import lightkurve as lk
    from ttvsurvey.agol_rebenchmark import offline_worker
    from ttvsurvey.stitched_search import search

    offline_worker()
    host = RUN_OUTPUTS["discovery"] / f"TIC{tic}"
    original = json.loads((host / "blind.json").read_text())
    if original["status"] != "failed" or "non-positive" not in original.get("error", ""):
        raise ValueError("Expected a failed primary fit with nonpositive PDCSAP")
    curves = []
    for name in original["products"]:
        lc = lk.read(product_path(name), quality_bitmask="default", flux_column="sap_flux").remove_nans()
        if (str(lc.meta["TICID"]) != tic or len(lc) < 100
                or abs(np.median(np.diff(lc.time.value)) * 86400 - 120) > 1
                or not np.allclose(lc.flux_err.value, lc.sap_flux_err.value, equal_nan=True)):
            raise ValueError(f"Unexpected SAP photometry in {name}")
        curves.append(lc.normalize())
    sectors = [int(lc.sector) for lc in curves]
    if sectors != original["sectors"] or len(set(sectors)) != len(sectors):
        raise ValueError("SAP sector inventory differs from the primary search")
    curve = lk.LightCurveCollection(curves).stitch(corrector_func=None)
    curve.sort("time")
    out = host / "sap_diagnostic"
    out.mkdir(exist_ok=True)
    fit = search(tic, curve, sectors, figure_prefix=out / "sap", all_figures=True)
    fit.update(tic_id=tic, sectors=sectors, products=original["products"], status="ok",
               flux_column="SAP_FLUX", quality_bitmask="default", eligible_for_primary_results=False)
    tmp = out / "result.json.tmp"
    tmp.write_text(json.dumps(fit, indent=2) + "\n")
    tmp.replace(out / "result.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-sap", metavar="TIC", help="Run a separate aperture-flux diagnostic")
    args = parser.parse_args()
    if args.fit_sap:
        fit_sap(args.fit_sap)
    else:
        run()
