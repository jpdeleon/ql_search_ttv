"""Blind, native-cadence Quicklook search on locally cached SPOC products."""
import argparse
import json
from contextlib import ExitStack
from pathlib import Path
import re
from unittest.mock import patch

import numpy as np
import pandas as pd

from ttvsurvey.config import RESULTS_DIR, ROOT, SETTINGS
from ttvsurvey.pilot import LIGHTKURVE_CACHE

PRODUCT = re.compile(r"tess\d+-s(\d+)-(\d+)-\d+-s")
OUTPUT = RESULTS_DIR / "discovery_coverage"
SEARCH_REVISION = "64fbc0814b4335a11a664748659a52cfcad32a9c"


CONTROL_OUTPUT = ROOT / "benchmarks" / "matched_controls"
RUN_OUTPUTS = {"discovery": RESULTS_DIR/"stitched_search",
               "calibration": RESULTS_DIR/"stitched_calibration", "controls": CONTROL_OUTPUT}


def control_hosts():
    pairs = pd.read_csv(RESULTS_DIR/"observed_controls/controls.csv", dtype={"control_tic_id":str})
    return set(pairs.control_tic_id.dropna())


def control_inventory():
    from ttvsurvey.pilot import LISTS

    tics = control_hosts()
    products = product_index(tics)
    measured = pd.read_csv(RESULTS_DIR/"observed_controls/sectors.csv", dtype={"tic_id":str})
    keys = set(measured.loc[measured.tic_id.isin(tics),["tic_id","sector"]].itertuples(index=False,name=None))
    for path in sorted(LISTS.glob("S*.csv")):
        listed = pd.read_csv(path, comment="#", usecols=["TICID"], dtype=str)
        keys.update((tic,int(path.stem[1:])) for tic in tics.intersection(listed.TICID))
    if {tic for tic,sector in keys} != tics:
        raise ValueError("Missing observed sector for a matched control host")
    rows = [(tic,sector,products[tic,sector].name if (tic,sector) in products else "")
            for tic,sector in sorted(keys)]
    table = pd.DataFrame(rows, columns=["tic_id","sector","product"])
    CONTROL_OUTPUT.mkdir(parents=True,exist_ok=True)
    path = CONTROL_OUTPUT/"spoc_products.csv"
    tmp = path.with_suffix(".tmp")
    table.to_csv(tmp,index=False)
    tmp.replace(path)
    print(len(tics),"control hosts;",len(keys),"expected sectors;",table["product"].ne("").sum(),"cached")


def product_index(tics):
    """Index native SPOC LC files once, retaining one processing version per sector."""
    products = {}
    shared = LIGHTKURVE_CACHE / "TESS"
    prefetched = ROOT / "cache" / "spoc_prefetch" / "products"
    # Keep the same product found by the original shared-cache inventory.
    # A prefetched file fills a missing sector even on a fresh inventory run.
    for root, pattern in ((prefetched, "*_lc.fits"), (shared, "tess*")):
        for entry in sorted(root.glob(pattern)):
            stem = entry.name.removesuffix("_lc.fits")
            match = PRODUCT.fullmatch(stem)
            if match and str(int(match[2])) in tics:
                path = entry if root == prefetched else entry / (stem + "_lc.fits")
                if path.is_file():
                    products[str(int(match[2])), int(match[1])] = path
    return products


def calibration_inventory():
    from ttvsurvey.step_injection import select_hosts
    from ttvsurvey.pilot import LISTS

    calibration, _ = select_hosts()
    products = product_index(set(calibration))
    trials = []
    for path in sorted(LISTS.glob("S*.csv")):
        selected = pd.read_csv(path, comment="#", usecols=["TICID"], dtype=str)
        sector = int(path.stem[1:])
        for tic in sorted(set(calibration).intersection(selected.TICID)):
            file = products.get((tic, sector))
            trials.append((tic, sector, file.name if file else ""))
    pd.DataFrame(trials, columns=["tic_id","sector","product"]).to_csv(
        OUTPUT / "calibration_spoc_products.csv", index=False)



def inventory():
    hosts = pd.read_csv(OUTPUT / "hosts_under_1gyr.csv", dtype={"tic_id": str, "sectors": str})
    products = product_index(set(hosts.tic_id))
    rows = []
    for row in hosts.itertuples():
        for sector in map(int, row.sectors.split(",")):
            path = products.get((row.tic_id, sector))
            rows.append((row.tic_id, sector, path.name if path else ""))
    table = pd.DataFrame(rows, columns=["tic_id", "sector", "product"])
    table.to_csv(OUTPUT / "spoc_products.csv", index=False)
    ready = table.assign(cached=table["product"].ne("")).groupby("tic_id").cached
    print(f"{ready.all().sum()}/{len(hosts)} hosts have every listed sector on disk; "
          f"{ready.sum().sum()}/{len(table)} expected sector products found.")


def load_curve(paths, tic):
    import lightkurve as lk

    curves = []
    sectors = []
    for path in paths:
        lc = lk.read(path, quality_bitmask="default", flux_column="pdcsap_flux").remove_nans()
        if str(lc.meta["TICID"]) != str(tic):
            raise ValueError(f"Wrong TIC in {path}")
        if len(lc) < 100 or abs(np.median(np.diff(lc.time.value)) * 86400 - 120) > 1:
            raise ValueError(f"Insufficient 120-second photometry in {path}")
        curves.append(lc.normalize())
        sectors.append(int(lc.sector))
    if len(set(sectors)) != len(sectors):
        raise ValueError("Duplicate sector in stitched light curve")
    curve = lk.LightCurveCollection(curves).stitch(corrector_func=None)
    curve.sort("time")
    return curve, sorted(sectors)


def manifest_curve(entries, tic):
    paths = [LIGHTKURVE_CACHE / "TESS" / name.removesuffix("_lc.fits") / name
             for name in entries["product"]]
    paths = [p if p.is_file() else ROOT / "cache" / "spoc_prefetch" / "products" / p.name for p in paths]
    return load_curve(paths, tic)


def calibration_plan():
    """Reconstruct the seeded draws from the same cached photometry and known-transit masks."""
    from ttvsurvey.injection import injected_times, residual_timing_range
    from ttvsurvey.lightcurves import transit_mask
    from ttvsurvey.step_injection import select_hosts, trial_specs
    from ttvsurvey.step_timing import ephemeris, rotation_period

    folder = RUN_OUTPUTS["calibration"]
    hosts, known = select_hosts()
    rows = []
    for host_index, tic in enumerate(hosts):
        host = folder / f"TIC{tic}"
        entries = pd.read_csv(host / "input_products.csv", dtype={"tic_id": str}).sort_values("sector")
        curve, sectors = manifest_curve(entries, tic)
        mask = transit_mask(curve.time.value, [ephemeris(pd.Series(r)) for r in known[tic]])
        time, flux = curve.time.value[~mask], curve.flux.value[~mask]
        rotation = rotation_period(time, flux, np.zeros(len(time), dtype=bool))
        minimum = np.nan
        if np.isfinite(rotation) and rotation > 0:
            angle = 2 * np.pi * (time - time[0]) / rotation
            design = np.column_stack((np.ones(len(time)), np.cos(angle), np.sin(angle)))
            _, cosine, sine = np.linalg.lstsq(design, flux, rcond=None)[0]
            minimum = time[0] + rotation * ((np.arctan2(sine, cosine) / (2 * np.pi) + 0.5) % 1)
        rng = np.random.default_rng([SETTINGS.seed, host_index])
        for index, (meta, spec) in enumerate(trial_specs(time[0], rng)):
            mid = injected_times(time, spec)
            # At exact first or fourth contact the injected trapezoid has zero depth.
            left = time.searchsorted(mid - spec.duration / 2, side="right")
            covered = time.searchsorted(mid + spec.duration / 2, side="left") > left
            trial = host / f"trial_{index:02}.json"
            if trial.exists():
                saved = json.loads(trial.read_text())
                if saved["status"] == "ok" and any(saved[k] != meta[k] for k in ("super_period", "draw", "depth", "period", "amplitude_min")):
                    raise ValueError(f"Seeded injection differs from archived result in {trial}")
            first = mid[covered][0] if covered.any() else np.nan
            epochs = np.rint((mid[covered] - spec.t0) / spec.period).astype(int)
            rows.append(dict(tic_id=tic, trial_index=index, seed=SETTINGS.seed, host_index=host_index,
                             **meta, cadence_s=120, n_sectors=len(sectors), baseline_days=np.ptp(time),
                             masked_cadences=int(mask.sum()), epochs_in_span=len(mid), epochs_with_data=int(covered.sum()),
                             sampled_oc_peak_to_peak_min=residual_timing_range(spec, epochs),
                             first_covered_mid_btjd=first, rotation_period_days=rotation,
                             rotation_minimum_btjd=minimum, first_covered_rotation_phase=((first-minimum)/rotation) % 1))
    path = folder / "injection_plan.csv"
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False)
    tmp.replace(path)


def save_tls_diagnostic(prefix, tic, tls, n_timed):
    """Show the actual blind TLS solution when Quicklook has no TTV figure."""
    import matplotlib.pyplot as plt

    fig, (power, folded) = plt.subplots(2,1,figsize=(8,6),layout="constrained")
    try:
        power.plot(tls.periods,tls.power,linewidth=0.7,color="0.3")
        power.axvline(tls.period,color="tab:red",linewidth=1)
        power.set(xlabel="Orbital period (days)", ylabel="TLS power",
                  title=f"TIC {tic}   ·   TLS period {tls.period:.5f} d   ·   {n_timed} timed transits")
        folded.scatter(tls.folded_phase,tls.folded_y,s=2,alpha=0.32,color="0.35",rasterized=True)
        folded.plot(tls.model_folded_phase,tls.model_folded_model,color="tab:red",linewidth=1.4)
        folded.set(xlabel="Orbital phase",ylabel="Normalized flux")
        path=Path(str(prefix)+"_tls.png")
        fig.savefig(path,dpi=120)
        return path.name
    finally:
        plt.close(fig)


def period_window_power(periods, power, reference_period, tolerance):
    """Summarize the completed blind scan inside the orbital recovery window."""
    periods, power = np.asarray(periods), np.asarray(power)
    valid = np.isfinite(periods) & np.isfinite(power)
    window = valid & (np.abs(periods / reference_period - 1) < tolerance)
    indices = np.flatnonzero(window)
    result = dict(relative_tolerance=tolerance,
                  grid_points_in_window=len(indices), finite_grid_points=int(valid.sum()))
    if indices.size:
        best = indices[np.argmax(power[indices])]
        result.update(best_period_days=float(periods[best]), best_power=float(power[best]),
                      grid_points_with_higher_power=int(np.sum(valid & (power > power[best]))))
    return result


def search(tic, curve, sectors, figure_prefix=None, pipeline="SPOC", cadence=120, all_figures=False,
           injected_period=None, control_periods=()):
    """Supply cached input to the normal ql run command and collect its timing decision."""
    from quicklook import tql
    from quicklook.cli.app import app

    metadata = {"basic_info": {"star_names": f"TIC{tic}", "tic_id": str(tic)},
                "coordinates": {"ra": curve.meta["RA_OBJ"], "dec": curve.meta["DEC_OBJ"]},
                "planet_parameters": []}
    result = {}

    def cached(ql, author, **kwargs):
        ql.pipeline = author.lower()
        ql.all_pipelines = [ql.pipeline]
        ql.sector = sectors if len(sectors) > 1 else sectors[0]
        ql.all_sectors = sectors
        ql.cadence = "short" if cadence <= 120 else "long"
        return curve.copy()

    def collect(ql):
        ql.Prot_ls = tql._gls_period(ql.init_gls())
        ql.vet_ttv_detection()
        tls = ql.tls_results
        if ql.ttv_source == "custom":
            raise ValueError("Blind search selected a custom timing ephemeris")
        if figure_prefix is not None:
            result["all_figures_requested"] = all_figures
            if all_figures or tls.get("ttv_detected", False):
                result["figures"] = [Path(p).name for p in ql._save_ttv_figures(figure_prefix)]
                if all_figures and not result["figures"]:
                    result["figures"] = [save_tls_diagnostic(figure_prefix,tic,tls,len(ql.ttv_times or []))]
        timed = getattr(ql, "_ttv_input_ephem", None)
        grid = np.asarray(tls.periods, dtype=float)
        result.update(grid_period_min=float(grid.min()), grid_period_max=float(grid.max()),
                      grid_period_count=len(grid), pipeline=ql.pipeline, cadence_s=cadence)
        if injected_period is not None:
            result["injected_period_power"] = dict(injected_period_days=injected_period, **period_window_power(
                grid, tls.power, injected_period, SETTINGS.period_tolerance))
        if control_periods:
            result["control_period_windows"] = [
                dict(reference_period_days=period, **period_window_power(grid, tls.power, period, SETTINGS.period_tolerance))
                for period in control_periods
            ]
        rotation = ql._rotation_period()
        result["vetting_rotation_period_days"] = float(rotation) if rotation is not None and np.isfinite(rotation) else None
        for key in ("ttv_rotation_alias", "ttv_low_snr", "ttv_spot_crossing", "ttv_period_match"):
            value = tls.get(key)
            result[key] = None if value is None else bool(value)
        result["timed_epochs"] = [dict(epoch=int(tt.epoch), tc_btjd=float(tt.tc),
                                       tc_err_days=float(tt.tc_err), snr=float(tt.snr))
                                  for tt in (ql.ttv_times or [])]
        result.update(found_period=float(tls.period), sde=float(tls.SDE),
                      tls_t0=float(tls.T0), tls_duration_days=float(tls.duration), timing_source=ql.ttv_source,
                      timing_period=timed[0] if timed else None,
                      timing_t0=timed[1] if timed else None,
                      n_timed=len(ql.ttv_times or []),
                      raw_detected=bool(tls.get("ttv_detected_raw", False)),
                      vetted=bool(tls.get("ttv_detected", False)),
                      robust_p=float(tls["ttv_pvalue_robust"]) if pd.notna(tls.get("ttv_pvalue_robust")) else None)

    args = ["run", "--name", f"TIC{tic}", "--pipeline", pipeline, "--sector", str(sectors[0]) if len(sectors) == 1 else "all",
            "--exptime", str(cadence), "--cores", "1", "--ttv-search", "--save"]
    from subprocess import check_output
    revision = check_output(["git", "-C", str(Path(tql.__file__).resolve().parent),
                             "rev-parse", "HEAD"], text=True).strip()
    if revision != SEARCH_REVISION:
        raise ValueError(f"Expected Quicklook {SEARCH_REVISION}, found {revision}")
    result.update(quicklook_args=args, quicklook_revision=revision)
    with ExitStack() as stack:
        stack.enter_context(patch.object(tql, "get_exofop_json", return_value=metadata))
        stack.enter_context(patch.object(tql.TessQuickLook, "get_simbad_obj_type", return_value=None))
        stack.enter_context(patch.object(tql.TessQuickLook, "get_lc", cached))
        stack.enter_context(patch.object(tql.TessQuickLook, "plot_tql", collect))
        app(args=args, standalone_mode=False)
    if not result:
        raise RuntimeError("Quicklook returned without a search result")
    return result


def run_target(tic, table, injection_index=None, control=False, masked_baseline=False):
    from ttvsurvey.agol_rebenchmark import offline_worker
    from ttvsurvey.ql_inject import injected_lc
    from ttvsurvey.recovery import classify_period
    from ttvsurvey.step_injection import PERIODS, select_hosts, trial_specs
    from ttvsurvey.step_timing import ephemeris
    from ttvsurvey.lightcurves import transit_mask

    offline_worker()
    entries = table[table.tic_id.eq(tic)].sort_values("sector")
    if not control and injection_index is None and not masked_baseline and entries["product"].isna().any():
        from ttvsurvey.spoc_prefetch import published_availability
        entries = entries[published_availability(entries).ne("absent_from_sector_manifest")]
    if entries.empty or entries["product"].isna().any():
        raise ValueError(f"Incomplete product inventory for TIC {tic}")
    curve, sectors = manifest_curve(entries, tic)
    result = {"tic_id": tic, "sectors": sectors, "products": entries["product"].tolist()}
    folder = RUN_OUTPUTS["controls" if control else "discovery"] / f"TIC{tic}"
    filename = "blind.json"
    if sum((control, injection_index is not None, masked_baseline)) > 1:
        raise ValueError("Choose one search mode")
    if injection_index is not None or masked_baseline:
        hosts, known = select_hosts()
        if tic not in hosts:
            raise ValueError(f"TIC {tic} is outside the calibration sample")
        siblings = [ephemeris(pd.Series(r)) for r in known[tic]]
        mask = transit_mask(curve.time.value, siblings)
        result["masked_cadences"] = int(mask.sum())
        curve = curve[~mask]
        result["baseline_days"] = float(np.ptp(curve.time.value))
        folder = RUN_OUTPUTS["calibration"] / f"TIC{tic}"
        if masked_baseline:
            folder = folder / "no_injection"
            result["injection"] = None
        else:
            rng = np.random.default_rng([SETTINGS.seed, hosts.index(tic)])
            meta, spec = list(trial_specs(curve.time.value[0], rng))[injection_index]
            curve = injected_lc(curve, spec)
            result.update(meta)
            filename = f"trial_{injection_index:02}.json"
    folder.mkdir(parents=True, exist_ok=True)
    try:
        from tempfile import TemporaryDirectory
        with TemporaryDirectory(dir=folder) as temp:
            prefix = Path(temp) / "blind" if injection_index is None else None
            result.update(search(tic, curve, sectors, figure_prefix=prefix, all_figures=control or masked_baseline,
                                 injected_period=spec.period if injection_index is not None else None,
                                 control_periods=tuple(PERIODS) if masked_baseline else ()))
            if prefix is not None:
                for suffix in ("_river.png", "_ttv.png", "_ttv_transits.png", "_tls.png"):
                    fresh = Path(temp) / ("blind" + suffix)
                    destination = folder / fresh.name
                    if fresh.exists():
                        fresh.replace(destination)
                    else:
                        destination.unlink(missing_ok=True)
        result["status"] = "ok"
    except Exception as error:
        result.update(status="failed", error_type=type(error).__name__, error=str(error))
    if result["status"] == "ok" and injection_index is not None:
        result["period_class"] = classify_period(result["found_period"], spec.period)
        result["timing_period_class"] = classify_period(result["timing_period"] or np.nan, spec.period)
        from ttvsurvey.injection import score_midtimes
        result["injection_timing"] = score_midtimes(curve.time.value, spec, result["timed_epochs"])
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / filename
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2) + "\n")
    tmp.replace(path)
    print(path, result["status"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("inventory")
    commands.add_parser("calibration-inventory")
    commands.add_parser("calibration-plan")
    commands.add_parser("control-inventory")
    run = commands.add_parser("run")
    run.add_argument("tic")
    mode = run.add_mutually_exclusive_group()
    mode.add_argument("--injection-index", type=int, choices=range(36))
    run.add_argument("--products", type=Path)
    mode.add_argument("--control", action="store_true")
    mode.add_argument("--masked-baseline", action="store_true", help="Search the same masked calibration host without injecting a transit")
    args = parser.parse_args()
    if args.command == "inventory":
        inventory()
    elif args.command == "control-inventory":
        control_inventory()
    elif args.command == "calibration-inventory":
        calibration_inventory()
    elif args.command == "calibration-plan":
        calibration_plan()
    else:
        default = "calibration_spoc_products.csv" if args.injection_index is not None or args.masked_baseline else "spoc_products.csv"
        table = pd.read_csv(args.products or ((CONTROL_OUTPUT if args.control else OUTPUT) / default), dtype={"tic_id": str})
        run_target(args.tic, table, args.injection_index, args.control, args.masked_baseline)
