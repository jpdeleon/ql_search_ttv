"""Run the pinned Quicklook CLI on the frozen Agol photometry without archive access.

MPLBACKEND=Agg MEMORY_PER_CPU_GB=6 scripts/limits.sh 4 .venv-null/bin/python -m ttvsurvey.agol_rebenchmark --workers 4
"""

import argparse
import faulthandler
import json
import os
import sys
import subprocess
from tempfile import TemporaryDirectory
from multiprocessing import get_context
from contextlib import ExitStack, redirect_stderr, redirect_stdout
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from ttvsurvey import agol, lightcurves, sector_gp_null, step_timing
from ttvsurvey.config import RESULTS_DIR, ROOT, SETTINGS

BENCHMARKS = ROOT / "benchmarks" / "agol_quicklook"
FLATTEN_CACHE = ROOT / "runs" / "agol_quicklook" / "wotan_cache"
CADENCE = 1800


def binned_curve(lc):
    """Mean time and normalized flux per observed 30-minute bin within each sector."""
    import lightkurve as lk
    from astropy.time import Time

    parts = []
    for sector in np.unique(lc.sector):
        sel = lc.sector == sector
        t, f = lc.time[sel], lc.flux[sel]
        _, bins = np.unique(np.floor(t * 86400 / CADENCE), return_inverse=True)
        n = np.bincount(bins)
        diff = np.diff(f)
        sigma = 1.4826 * np.median(abs(diff - np.median(diff))) / np.sqrt(2)
        parts.append(np.column_stack((np.bincount(bins, weights=t)/n,
                                      np.bincount(bins, weights=f)/n,
                                      max(sigma, 1e-9)/np.sqrt(n))))
    t, f, err = np.vstack(parts).T
    order = np.argsort(t)
    return lk.TessLightCurve(time=Time(t[order], format="btjd", scale="tdb"),
                             flux=f[order], flux_err=err[order])


def flags(row, method, baseline):
    ephem = step_timing.ephemeris(row)
    # TLS runs before custom-ephemeris timing. Keep its preliminary search bounded
    # around the supplied period when enough baseline exists to search that period.
    # The solar-density TLS grid starts near 0.60 d. For shorter-period
    # planets only the preliminary search moves; timing uses the catalog P.
    center = max(0.65, min(ephem.period, baseline / 4))
    # At 30-minute cadence the pinned TLS transit template for WASP-47 e
    # has no in-transit samples. Search for its transiting sibling in TLS
    # and retain the original ephemeris of e for the subsequent TTV search.
    if row.planet_id == "WASP-47 e":
        center = 4.159151  # WASP-47 b in the frozen catalog
    return ["run", "--name", f"TIC{row.tic_id}", "--pipeline", row.author,
            "--sector", "all", "--exptime", str(CADENCE), "--cores", "1",
            "--flatten-method", method, "--edge-cutoff", "0",
            *(["--window-length", "1"] if method != "gp-joint" else []),
            *(["--gp-kernel", "squared_exp", "--gp-kernel-size", "1"] if method == "gp" else []),
            "--period-limits", str(center * 0.98), str(center * 1.02),
            "--custom-ephem", str(ephem.t0), "0.001", str(ephem.period), "0.00001",
            str(ephem.duration if ephem.duration <= 1 else ephem.duration * 24),
            str(ephem.duration / 10 if ephem.duration <= 1 else ephem.duration * 2.4),
            "--ttv-search", "--ttv-window", "2", "--ttv-null", "20", "--save"]


def run_arm(row, method, figure_prefix=None, *, lc=None, save_times=False):
    from joblib import Memory
    from quicklook import tql
    from quicklook.cli.app import app

    ephem = step_timing.ephemeris(row)
    if lc is None:
        lc = lightcurves.fetch(int(row.tic_id), row.author)
    if list(map(int, row.sectors.split())) != lc.meta["sectors"]:
        raise ValueError(f"Sector mismatch for {row.planet_id}")
    curve = binned_curve(lc)
    sectors = list(lc.meta["sectors"])
    args = flags(row, method, np.ptp(curve.time.value))
    result = {"args": args, "n_native": len(lc.time), "n_input": len(curve)}

    def cached_lc(ql, author, **kwargs):
        ql.pipeline = author.lower()
        ql.all_pipelines = [ql.pipeline]
        ql.sector = sectors if len(sectors) > 1 else sectors[0]
        ql.all_sectors = sectors
        ql.cadence = "long"
        return curve.copy()

    def collect(ql):
        # Normally the summary plot computes rotation and calls vet_ttv_detection.
        # Use Quicklook's GLS directly, skipping the online finder chart.
        prot = tql._gls_period(ql.init_gls())
        ql.Prot_ls = prot
        ql.vet_ttv_detection()
        if figure_prefix is not None:
            with patch.object(ql, "target_name", f"{row.planet_id} ({method})"):
                ql._save_ttv_figures(figure_prefix)
        res = ql.tls_results
        if ql._custom_ephemeris() is None or ql.ttv_source != "custom":
            raise RuntimeError("Quicklook did not use the catalog ephemeris")
        if save_times:
            result["epochs"] = [dict(tc_bjd=float(t.tc)+step_timing.BTJD_OFFSET,
                                     tc_err=float(t.tc_err), epoch=int(t.epoch))
                                for t in ql.ttv_times]
        stats = ql.ttv_stats
        visits = len(ql.ttv_local.usable_visits()) if ql.ttv_local else 0
        visit_p = res.get("ttv_local_visit_pvalue", np.nan)
        snr = ql._ttv_snr_median()
        fitted_period = stats.ephemeris.period if stats.ephemeris else np.nan
        planet = (stats.detected and abs(fitted_period / ephem.period - 1) < SETTINGS.period_tolerance
                  and snr is not None and snr >= SETTINGS.snr_median_min)
        local = visits >= SETTINGS.min_visits_visit_route and visit_p < SETTINGS.pvalue_max
        result.update(n_timed=len(ql.ttv_times), n_visits=visits, prot_days=prot,
                      p=stats.pvalue, robust_p=stats.pvalue_robust, median_snr=snr,
                      fitted_period=fitted_period, visit_p=visit_p, raw=bool(stats.detected),
                      vetted=bool(res["ttv_detected"]), null_fap=res.get("ttv_null_fap", np.nan),
                      planet_route=bool(planet), visit_route=bool(local),
                      benchmark_pass=bool(ql.ttv_times and (planet or local)))

    meta = {"basic_info": {"star_names": f"TIC{row.tic_id}", "tic_id": str(row.tic_id)},
            "coordinates": {"ra": row.ra, "dec": row.dec}, "planet_parameters": []}
    # Identical photometry and Wotan arguments recur for planets around one host.
    # Cache the unmodified function by its inputs, including all kernel options.
    cached_flatten = Memory(FLATTEN_CACHE, verbose=0).cache(tql.flatten)
    with ExitStack() as stack:
        stack.enter_context(patch.object(tql, "flatten", cached_flatten))
        stack.enter_context(patch.object(tql, "get_exofop_json", return_value=meta))
        stack.enter_context(patch.object(tql.TessQuickLook, "get_simbad_obj_type", return_value=None))
        stack.enter_context(patch.object(tql.TessQuickLook, "get_lc", cached_lc))
        stack.enter_context(patch.object(tql.TessQuickLook, "plot_tql", collect))
        app(args=args, standalone_mode=False)
    return result


def run_one(row, method, figures=False, require_epochs=False):
    folder = BENCHMARKS / step_timing.slug(row.planet_id)
    folder.mkdir(parents=True, exist_ok=True)
    saved = folder / f"{method}.json"
    missing = pd.isna(row.author)
    products = [folder / f"{method}{suffix}" for suffix in ("_river.png", "_ttv.png", "_ttv_transits.png")]
    if saved.exists() and not missing:
        cached = json.loads(saved.read_text())
        epochs = cached.get("epochs")
        has_epochs = isinstance(epochs, list) and len(epochs) == cached.get("n_timed")
        has_figures = not figures or products[0].is_file()
        if cached["status"] == "ok" and has_figures and (has_epochs or not require_epochs):
            return cached
    if missing:
        for path in [*products, folder / f"{method}.log"]:
            path.unlink(missing_ok=True)
        result = {"status": "no_light_curve", "benchmark_pass": False, "vetted": False}
    else:
        with (folder / f"{method}.log").open("w") as log, redirect_stdout(log), redirect_stderr(log):
            faulthandler.dump_traceback_later(90, repeat=True, file=log)
            try:
                with TemporaryDirectory(dir=folder) as temp:
                    prefix = Path(temp) / method if figures or any(p.is_file() for p in products) else None
                    result = {"status": "ok", **run_arm(row, method, prefix, save_times=True)}
                    for product in products:
                        fresh = Path(temp) / product.name
                        if fresh.exists():
                            fresh.replace(product)
                        else:
                            product.unlink(missing_ok=True)
            except Exception:
                import traceback
                traceback.print_exc(file=log)
                raise
            finally:
                faulthandler.cancel_dump_traceback_later()
    result = {"planet_id": row.planet_id, "method": method, **result}
    tmp = saved.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, default=lambda x: x.item()) + "\n")
    tmp.replace(saved)
    return result


def run_job(job):
    row, method, figures, require_epochs = job
    key = (row.planet_id, method)
    try:
        return key, run_one(row, method, figures, require_epochs), None
    except Exception as error:
        return key, None, str(error)


def offline_worker():
    import resource
    import socket

    from loguru import logger

    step_timing.cache_only_worker()
    logger.remove()
    logger.add(lambda message: sys.stderr.write(str(message)), level="INFO")
    # Fail an oversized fit individually so other planets can still finish.
    memory = int(os.environ.get("AGOL_WORKER_GIB", "5")) * 1024**3
    resource.setrlimit(resource.RLIMIT_AS, (memory, memory))

    def deny_network(event, args):
        if event == "socket.getaddrinfo" or (event == "socket.connect" and
                                              args[0].family != socket.AF_UNIX):
            raise OSError(f"Network access disabled in cached benchmark: {event}")

    sys.addaudithook(deny_network)


def main():
    global BENCHMARKS, FLATTEN_CACHE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--planet")
    parser.add_argument("--require-epochs", action="store_true",
                        help="Refresh cached fits that lack individual mid-times and timing errors")
    parser.add_argument("--figures", action="store_true", help="Save Quicklook TTV figures in each target folder")
    parser.add_argument("--post112", action="store_true",
                        help="Benchmark the Quicklook #112 merge checkout in runs/post112/quicklook")
    args = parser.parse_args()
    if not 1 <= args.workers <= min(30, len(os.sched_getaffinity(0))):
        parser.error("workers must fit CPU affinity and the shared-server ceiling")
    if args.post112:
        clone = (ROOT / "runs" / "post112" / "quicklook").resolve()
        revision = subprocess.check_output(["git", "-C", str(clone), "rev-parse", "HEAD"], text=True).strip()
        if revision != "64fbc0814b4335a11a664748659a52cfcad32a9c":
            parser.error("expected the pinned Quicklook #112 merge")
        BENCHMARKS = ROOT / "benchmarks" / "agol_quicklook_post112"
        FLATTEN_CACHE = ROOT / "runs" / "post112" / "wotan_cache"
    else:
        sector_gp_null.check_null_revision()
        clone = sector_gp_null.CLONES["null"].resolve()
    quicklook = find_spec("quicklook")
    if quicklook is None or not Path(quicklook.origin).resolve().is_relative_to(clone):
        parser.error("use .venv-null with the pinned Quicklook checkout")
    planets = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv", dtype={"tic_id": str})
    if set(planets.system) != set(pd.read_csv(agol.TARGETS).system):
        raise ValueError("Incomplete Agol snapshot")
    old = pd.read_csv(RESULTS_DIR / "agol2025_timing.csv", dtype={"tic_id": str, "sectors": str})
    table = old.merge(planets.dropna(subset=["planet_id"]), on=["planet_id", "tic_id"],
                      validate="one_to_one", how="outer", suffixes=("_original", ""), indicator=True)
    if not table["_merge"].eq("both").all():
        raise ValueError("Benchmark list differs from original")
    if args.planet:
        table = table[table.planet_id == args.planet]
        if table.empty:
            parser.error("unknown planet")
    # Finish short observations first so an interrupted run retains the largest
    # possible number of complete target comparisons.
    table = table.assign(_n_sectors=table.sectors.fillna("").str.split().str.len()).sort_values(
        "_n_sectors", kind="stable"
    )
    jobs = [(row, method, args.figures, args.require_epochs) for _, row in table.iterrows()
            for method in ("gp", "biweight", "gp-joint")]
    results, failures = [], []
    with get_context("fork").Pool(args.workers, initializer=offline_worker, maxtasksperchild=6) as pool:
        for i, (key, result, error) in enumerate(pool.imap_unordered(run_job, jobs), 1):
            if error is None:
                results.append(result)
            else:
                failures.append((key, error))
            print(i, "/", len(jobs), key, flush=True)
    report_dir = BENCHMARKS / step_timing.slug(args.planet) if args.planet else BENCHMARKS
    flagged_ids = set(table.loc[table.ttv_flag.eq(1), "planet_id"])
    summary = {"targets": len(table), "flagged_targets": len(flagged_ids), "methods": {},
               "failures": [{"planet": key[0], "method": key[1], "error": error}
                            for key, error in failures]}
    for method in ("biweight", "gp", "gp-joint"):
        rows = [r for r in results if r["method"] == method]
        flagged = [r for r in rows if r["planet_id"] in flagged_ids]
        summary["methods"][method] = {
            "completed": sum(r["status"] == "ok" for r in rows),
            "no_light_curve": sum(r["status"] == "no_light_curve" for r in rows),
            "flagged_recovered": sum(r["benchmark_pass"] for r in flagged),
            "flagged_vetted": sum(r["vetted"] for r in flagged),
        }
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)
    if failures:
        sys.exit(1)
    if args.planet:
        return
    out = table[["system", "planet_id", "tic_id", "author", "sectors", "ttv_flag"]].copy()
    out["original_pass"] = table.status_original.eq("timed") & (
        table.planet_route_pass.eq(True) | table.visit_route_pass.eq(True))
    arms = pd.DataFrame(results).drop(columns=["args", "epochs"], errors="ignore")
    for method, group in arms.groupby("method"):
        out = out.merge(group.drop(columns="method").set_index("planet_id").add_prefix(f"{method}_"),
                        on="planet_id", validate="one_to_one")
    output = BENCHMARKS / "agol2025_quicklook.csv"
    if output.exists():
        previous = pd.read_csv(output, usecols=["planet_id"])
        for planet in set(previous.planet_id) - set(out.planet_id):
            folder = BENCHMARKS / step_timing.slug(planet)
            if not folder.is_dir() or folder.is_symlink():
                continue
            for method in ("biweight", "gp", "gp-joint"):
                for suffix in (".json", ".log", "_river.png", "_ttv.png", "_ttv_transits.png"):
                    (folder / f"{method}{suffix}").unlink(missing_ok=True)
            (folder / "summary.json").unlink(missing_ok=True)
            if not any(folder.iterdir()):
                folder.rmdir()
    tmp = output.with_suffix(".csv.tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(output)


if __name__ == "__main__":
    main()
