"""Run and resume blind Quicklook discovery or injection trials from a local manifest."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd

from ttvsurvey.config import RESULTS_DIR
from ttvsurvey.stitched_search import CONTROL_OUTPUT, OUTPUT, RUN_OUTPUTS, SEARCH_REVISION, control_hosts


def cached_result(path, kind, products):
    if path.exists():
        prior = json.loads(path.read_text())
        if (prior["status"] == "ok" and prior.get("products") == products
                and prior.get("quicklook_revision") == SEARCH_REVISION
                and "raw_detected" in prior and "quicklook_args" in prior
                and (kind != "controls" or (prior.get("all_figures_requested") and prior.get("figures")))
                and all((path.parent / name).is_file() for name in prior.get("figures", []))):
            return prior
    return None


def run_one(job):
    kind, tic, index, table, products, timeout = job
    calibration = kind == "calibration"
    folder = RUN_OUTPUTS[kind] / f"TIC{tic}"
    filename = f"trial_{index:02}" if calibration else "blind"
    path = folder / (filename + ".json")
    prior = cached_result(path, kind, products)
    if prior is not None:
        return prior
    folder.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, "-m", "ttvsurvey.stitched_search", "run", tic, "--products", str(table)]
    if kind == "controls":
        command += ["--control"]
    if calibration:
        command += ["--injection-index", str(index)]
    last_fit_error = {}
    with (folder / (filename + ".log")).open("w") as log:
        for attempt in (1, 2):
            print(f"Worker attempt {attempt}", file=log, flush=True)
            try:
                proc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
                if proc.returncode == 0 and path.exists():
                    result = json.loads(path.read_text())
                    if result.get("products") != products:
                        raise ValueError(f"Worker used unexpected products for TIC {tic}")
                    if result["status"] == "ok":
                        return result
                    last_fit_error = result
                    failure = result.get("error", "Quicklook fit failed")
                else:
                    failure = f"worker exit {proc.returncode}"
            except subprocess.TimeoutExpired:
                failure = f"worker timeout after {timeout} s"
    row = {**last_fit_error, "tic_id": tic, "status": "failed", "error": failure, "trial_index": index,
           "products": products, "attempts": attempt}
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(row) + "\n")
    tmp.replace(path)
    return row


def recovery_stage(row, significant_orbit):
    """Return the first unmet requirement for end-to-end timing recovery."""
    if row["period_class"] != "P":
        return "orbital alias" if row["period_class"].startswith("alias ") else "different orbital period"
    if not significant_orbit:
        return "orbital peak below SDE threshold"
    if row.get("n_timed") == 0:
        return "zero timed transits"
    if row["timing_period_class"] != "P":
        return "different or unavailable timing period"
    if row["vetted"]:
        return "vetted at injected period"
    if row.get("raw_detected") is None:
        return "raw timing decision unavailable"
    if not row["raw_detected"]:
        return "raw timing test failed"
    return "rejected by vetting"


def calibration_bins(folder, hosts):
    """Count each planned cell, including missing trials and constant-period draws."""
    from itertools import product
    from scipy.stats import beta
    from ttvsurvey.injection import fit_timing_amplitude
    from ttvsurvey.step_blind import SDE_MIN
    from ttvsurvey.step_injection import PERIODS, DEPTHS, AMPLITUDES_MIN

    cells = {}
    host_outcomes = {}
    flagged_trials = []
    assessed = []
    timing_rows = []
    for index, key in enumerate(product(PERIODS, DEPTHS, AMPLITUDES_MIN)):
        cell = cells.setdefault(key, dict(planned=0, pending=0, failed=0, successful=0,
                                          period_exact=0, period_alias=0, blind_period_recovered=0,
                                          blind_and_raw_at_true_period=0,
                                          blind_and_vetted_at_true_period=0, raw_assessed=0,
                                          raw_detected=0, vetted=0, vetted_at_true_period=0))
        for tic in hosts:
            cell["planned"] += 1
            path = folder / f"TIC{tic}" / f"trial_{index:02}.json"
            if not path.exists():
                cell["pending"] += 1
                continue
            row = json.loads(path.read_text())
            if row["status"] != "ok":
                cell["failed"] += 1
                assessed.append((tic, index, "failed", False, False))
                continue
            if (row["period"], row["depth"], row["amplitude_min"]) != key:
                raise ValueError(f"Injection metadata disagrees with grid in {path}")
            cell["successful"] += 1
            exact = row["period_class"] == "P"
            blind_period_recovered = exact and row["sde"] >= SDE_MIN
            vetted_at_true_period = row["vetted"] and row["timing_period_class"] == "P"
            cell["period_exact"] += exact
            cell["blind_period_recovered"] += blind_period_recovered
            cell["blind_and_vetted_at_true_period"] += blind_period_recovered and vetted_at_true_period
            cell["period_alias"] += row["period_class"].startswith("alias ")
            cell["raw_assessed"] += "raw_detected" in row
            cell["raw_detected"] += bool(row.get("raw_detected"))
            cell["blind_and_raw_at_true_period"] += bool(
                blind_period_recovered and row["timing_period_class"] == "P" and row.get("raw_detected"))
            cell["vetted"] += row["vetted"]
            cell["vetted_at_true_period"] += vetted_at_true_period
            assessed.append((tic, index, "ok", row["vetted"], blind_period_recovered and vetted_at_true_period))
            score = row.get("injection_timing", {})
            amplitude, amplitude_error = None, None
            if row["amplitude_min"] > 0 and score.get("pairs"):
                amplitude, amplitude_error = fit_timing_amplitude(
                    score["pairs"], row["period"], row["super_period"], row["modulation_phase_rad"])
            power = row.get("injected_period_power", {})
            timing_rows.append(dict(
                tic_id=tic, trial_index=index, period=row["period"], depth=row["depth"], amplitude_min=row["amplitude_min"],
                recovery_stage=recovery_stage(row, blind_period_recovered),
                low_snr=row.get("ttv_low_snr"), blind_sde=row["sde"],
                injected_window_max_power=power.get("best_power"),
                injected_window_best_period_days=power.get("best_period_days"),
                injected_window_grid_points=power.get("grid_points_in_window"),
                blind_period_recovered=blind_period_recovered, timing_period_class=row["timing_period_class"],
                raw_detected=row.get("raw_detected"), rotation_alias=row.get("ttv_rotation_alias"),
                vetting_rotation_period_days=row.get("vetting_rotation_period_days"),
                sampled_injected_epochs=score.get("sampled_injected_epochs"),
                n_timed=row.get("n_timed"), matched_epochs=score.get("matched_epochs", 0 if row.get("n_timed") == 0 else None),
                median_absolute_difference_min=score.get("median_absolute_difference_min"),
                matched_oc_peak_to_peak_min=score.get("injected_oc_peak_to_peak_after_linear_fit_min"),
                fitted_amplitude_min=amplitude, fitted_amplitude_err_min=amplitude_error,
                vetted=row["vetted"],
            ))
            host_outcomes.setdefault(key, {}).setdefault(tic, []).append((bool(row["vetted"]), bool(vetted_at_true_period)))
            if row["vetted"]:
                baseline_path = path.parent / "no_injection/blind.json"
                baseline = json.loads(baseline_path.read_text()) if baseline_path.exists() else {}
                # Comparing different apertures, masks or software would confound the injection test.
                paired = baseline.get("status") == "ok" and all(
                    field in row and field in baseline and row[field] == baseline[field]
                    for field in ("tic_id", "sectors", "products", "masked_cadences", "pipeline",
                                  "cadence_s", "quicklook_revision", "quicklook_args")
                )
                flagged_trials.append(dict(
                    tic_id=tic, trial_index=index, injected_period=row["period"],
                    amplitude_min=row["amplitude_min"], timing_period=row.get("timing_period"),
                    timing_period_class=row["timing_period_class"], n_timed=row.get("n_timed"),
                    baseline_comparable=paired,
                    baseline_found_period=baseline.get("found_period") if paired else None,
                    baseline_raw_detected=baseline.get("raw_detected") if paired else None,
                    baseline_vetted=baseline.get("vetted") if paired else None,
                    baseline_timing_period=baseline.get("timing_period") if paired else None,
                    baseline_n_timed=baseline.get("n_timed") if paired else None,
                ))
    rows = []
    for (per, depth, amp), counts in cells.items():
        k, n = counts["vetted"], counts["successful"]
        upper = None if not n else (1.0 if k == n else beta.ppf(0.95, k + 1, n - k))
        # The two constant-period draws reuse each host's light curve. Count a
        # host once and require every planned draw before scoring that host.
        outcomes = host_outcomes.get((per, depth, amp), {})
        complete = [flags for flags in outcomes.values() if len(flags) == AMPLITUDES_MIN.count(amp)]
        n_hosts = len(complete)
        flagged = sum(any(flag for flag, _ in draws) for draws in complete)
        at_period = sum(any(match for _, match in draws) for draws in complete)

        def host_upper95(count):
            if not n_hosts:
                return None
            return 1.0 if count == n_hosts else beta.ppf(0.95, count + 1, n_hosts - count)

        rows.append(dict(period=per, depth=depth, amplitude_min=amp, **counts,
                         successful_hosts=len(outcomes), flagged_hosts=sum(any(flag for flag, _ in draws) for draws in outcomes.values()),
                         fully_assessed_hosts=len(complete), flagged_fully_assessed_hosts=flagged,
                         fully_assessed_host_flag_fraction=flagged / n_hosts if n_hosts else None,
                         fully_assessed_host_flag_upper95=host_upper95(flagged),
                         fully_assessed_hosts_vetted_at_true_period=at_period,
                         fully_assessed_host_true_period_upper95=host_upper95(at_period),
                         blind_and_vetted_at_true_period_fraction=counts["blind_and_vetted_at_true_period"] / n if n else None,
                         vetted_fraction=k / n if n else None, vetted_upper95_binomial=upper))
    path = folder / "recovery_by_bin.csv"
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False)
    tmp.replace(path)
    path = folder / "flagged_trials.csv"
    columns = ["tic_id", "trial_index", "injected_period", "amplitude_min", "timing_period",
               "timing_period_class", "n_timed", "baseline_comparable", "baseline_vetted",
               "baseline_timing_period", "baseline_n_timed", "baseline_found_period", "baseline_raw_detected"]
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(flagged_trials, columns=columns).sort_values(["tic_id", "trial_index"]).to_csv(tmp, index=False)
    tmp.replace(path)
    columns = ["tic_id", "trial_index", "period", "depth", "amplitude_min", "recovery_stage", "low_snr", "blind_sde",
               "injected_window_max_power", "injected_window_best_period_days", "injected_window_grid_points", "blind_period_recovered",
               "timing_period_class", "n_timed", "sampled_injected_epochs", "matched_epochs", "median_absolute_difference_min",
               "matched_oc_peak_to_peak_min", "fitted_amplitude_min", "fitted_amplitude_err_min", "raw_detected", "rotation_alias", "vetting_rotation_period_days", "vetted"]
    path = folder / "timing_recovery.csv"
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(timing_rows, columns=columns).sort_values(["tic_id", "trial_index"]).to_csv(tmp, index=False)
    tmp.replace(path)
    if (folder / "injection_plan.csv").exists():
        plan = pd.read_csv(folder / "injection_plan.csv", dtype={"tic_id": str})
        outcomes = pd.DataFrame(assessed, columns=["tic_id", "trial_index", "status", "flagged", "recovered"])
        expected = {(str(tic), i) for tic in hosts for i in range(len(PERIODS) * len(DEPTHS) * len(AMPLITUDES_MIN))}
        if set(zip(plan.tic_id, plan.trial_index)) != expected:
            raise ValueError("Injection plan and recovery grid have different denominators")
        plan = plan.merge(outcomes, on=["tic_id", "trial_index"], how="left", validate="one_to_one")
        plan["successful"] = plan.status.eq("ok")
        plan["failed"] = plan.status.eq("failed")
        plan["pending"] = plan.status.isna()
        for field in ("flagged", "recovered"):
            plan[field] = plan[field].eq(True).astype(int)
        plan["baseline_days_bin"] = pd.cut(plan.baseline_days, [0, 30, 365, float("inf")], right=False)
        plan["modulation_days_bin"] = pd.cut(plan.super_period, [0, 200, 400, float("inf")], right=False)
        plan["rotation_phase_bin"] = pd.cut(plan.first_covered_rotation_phase, [0, .25, .5, .75, 1], right=False)
        blocks = []
        dimensions = ["baseline_days_bin", "modulation_days_bin", "rotation_phase_bin", "cadence_s"]
        if "sampled_oc_peak_to_peak_min" in plan:
            plan["sampled_oc_range_min_bin"] = pd.cut(plan.sampled_oc_peak_to_peak_min,
                                                      [0, 1, 5, 15, float("inf")], right=False)
            dimensions.append("sampled_oc_range_min_bin")
        for dimension in dimensions:
            plan["bin"] = plan[dimension].astype("string").fillna("unknown")
            block = plan.groupby(["amplitude_min", "bin"]).agg(
                planned=("tic_id", "size"), planned_hosts=("tic_id", "nunique"), successful=("successful", "sum"),
                pending=("pending", "sum"), failed=("failed", "sum"), flagged=("flagged", "sum"),
                blind_and_vetted_at_true_period=("recovered", "sum")).reset_index()
            blocks.append(block.assign(dimension=dimension))
        path = folder / "recovery_by_observing_conditions.csv"
        tmp = path.with_suffix(".tmp")
        pd.concat(blocks, ignore_index=True).to_csv(tmp, index=False)
        tmp.replace(path)
        blind_path = folder.parent / "blind_trials.csv"
        timing_path = folder.parent / "injection_trials.csv"
        if blind_path.exists() and timing_path.exists():
            compare_historical_trials(folder, plan, timing_rows, blind_path, timing_path, SDE_MIN)
        write_calibration_summary(folder, plan, SDE_MIN)


def compare_historical_trials(folder, plan, timing_rows, blind_path, timing_path, sde_min):
    """Compare outcomes only for shared successful draws, preserving every planned cell."""
    keys = ["tic_id", "period", "depth", "amplitude_min", "draw"]
    blind = pd.read_csv(blind_path, dtype={"tic_id": str}).query("status == 'ok'").copy()
    blind["historical_orbit"] = blind.period_class.eq("P") & blind.sde.ge(sde_min)
    timing = pd.read_csv(timing_path, dtype={"tic_id": str}).query("status == 'ok'").copy()
    timing["historical_timing"] = timing.planet_route_vetted | timing.visit_route
    pairs = plan.merge(blind[keys + ["historical_orbit", "super_period"]], on=keys,
                       how="left", validate="one_to_one", suffixes=("", "_blind"))
    pairs = pairs.merge(timing[keys + ["historical_timing", "planet_route_vetted", "visit_route", "super_period"]], on=keys,
                        how="left", validate="one_to_one", suffixes=("", "_timing"))
    for field in ("super_period_blind", "super_period_timing"):
        if (pairs[field] - pairs.super_period).abs().gt(1e-8).any():
            raise ValueError("Historical and stitched trials have different injection draws")
    orbit = pd.DataFrame(timing_rows, columns=["tic_id", "trial_index", "blind_period_recovered",
                                               "raw_detected", "rotation_alias", "vetted", "n_timed"])
    pairs = pairs.merge(orbit, on=["tic_id", "trial_index"], how="left", validate="one_to_one")
    cells = ["period", "depth", "amplitude_min"]
    counts = pairs.groupby(cells).size().rename("planned")
    matched = pairs.dropna(subset=["historical_orbit", "historical_timing", "blind_period_recovered"]).copy()
    matched["historical_end_to_end"] = matched.historical_orbit & matched.historical_timing
    matched["both_end_to_end"] = matched.historical_end_to_end & matched.recovered.eq(1)
    matched["both_orbit"] = matched.historical_orbit & matched.blind_period_recovered
    columns = keys + ["trial_index", "historical_orbit", "planet_route_vetted", "visit_route",
                      "historical_end_to_end", "blind_period_recovered", "n_timed", "raw_detected",
                      "rotation_alias", "vetted", "recovered"]
    trial_path = folder / "historical_recovery_by_trial.csv"
    tmp = trial_path.with_suffix(".tmp")
    matched[columns].sort_values(cells + ["tic_id", "draw"]).to_csv(tmp, index=False)
    tmp.replace(trial_path)
    outcomes = matched.groupby(cells).agg(
        paired=("tic_id", "size"), paired_hosts=("tic_id", "nunique"),
        historical_orbit=("historical_orbit", "sum"), native_orbit=("blind_period_recovered", "sum"),
        both_orbit=("both_orbit", "sum"), historical_end_to_end=("historical_end_to_end", "sum"),
        native_end_to_end=("recovered", "sum"), both_end_to_end=("both_end_to_end", "sum"))
    path = folder / "historical_recovery_by_bin.csv"
    tmp = path.with_suffix(".tmp")
    counts.to_frame().join(outcomes).fillna(0).astype(int).to_csv(tmp)
    tmp.replace(path)


def refresh_competing_periods(folder, plan):
    """Compare the fixed shallow-injection sample with its masked, uninjected fits."""
    path = folder / "shallow_competing_periods.csv"
    table = pd.read_csv(path, dtype={"tic_id": str}, float_precision="round_trip")
    periods = ["constant_draw0_period_days", "constant_draw1_period_days",
               "ttv10_period_days", "ttv30_period_days"]
    mask_counts = plan.set_index(["tic_id", "trial_index"]).masked_cadences
    checked, matched, failed = 0, 0, 0
    rotation_available = rotation_matches = 0
    table["uninjected_peak_over_rotation_period"] = float("nan")
    table["uninjected_period_days"] = float("nan")
    table["all_five_within_1pct"] = pd.Series(pd.NA, index=table.index, dtype="boolean")
    for i, row in table.iterrows():
        host = folder / ("TIC" + row.tic_id)
        baseline = host / "no_injection" / "blind.json"
        if not baseline.exists():
            continue
        result = json.loads(baseline.read_text())
        if result["status"] != "ok":
            failed += 1
            continue
        keys = ["tic_id", "products", "sectors", "quicklook_revision", "quicklook_args"]
        peaks = [result["found_period"]]
        for trial, column in enumerate(periods):
            injected = json.loads((host / f"trial_{trial:02}.json").read_text())
            masked = injected.get("masked_cadences", mask_counts.loc[(row.tic_id, trial)])
            if (result["masked_cadences"] != masked or result["injection"] is not None or any(result[k] != injected[k] for k in keys)
                    or abs(injected["found_period"] - row[column]) > 1e-9):
                raise ValueError(f"Unmatched baseline or injected period for TIC {row.tic_id}, trial {trial}")
            peaks.append(injected["found_period"])
        rotation = result.get("vetting_rotation_period_days")
        if rotation is not None and rotation > 0:
            ratio = peaks[0] / rotation
            table.loc[i, "uninjected_peak_over_rotation_period"] = ratio
            rotation_available += 1
            rotation_matches += int(any(abs(ratio / factor - 1) <= 0.01 for factor in (0.5, 1, 2)))
        agrees = max(peaks) / min(peaks) <= 1.01
        table.loc[i, "uninjected_period_days"] = peaks[0]
        table.loc[i, "all_five_within_1pct"] = agrees
        checked += 1
        matched += int(agrees)
    tmp = path.with_suffix(".tmp")
    table.to_csv(tmp, index=False)
    tmp.replace(path)
    return (f"Uninjected fits completed for {checked}/{len(table)} hosts that missed both variable-timing "
            f"injections. {failed} failed and {len(table) - checked - failed} are pending. On {matched}/{checked} "
            "completed hosts the pre-injection peak and all four injected peaks span at most 1% in period. "
            f"Among the {rotation_available} baselines with a rotation estimate, {rotation_matches} had "
            "a peak within 1% of half, once or twice that rotation period. "
            "[Per-host periods](shallow_competing_periods.csv)")


def write_calibration_summary(folder, plan, sde_min):
    """Write a checkpoint from the same per-trial decisions used by the recovery tables."""
    done = int(plan.successful.sum())
    failed = int(plan.failed.sum())
    pending = int(plan.pending.sum())
    if done + failed + pending != len(plan):
        raise ValueError("Calibration trial status counts do not partition the plan")
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    status = "Partial" if pending else ("Finished with failures" if failed else "Complete")
    counts = dict(as_of=timestamp, planned_hosts=int(plan.tic_id.nunique()), planned_trials=len(plan),
                  successful=done, failed=failed, pending=pending, vetted=int(plan.flagged.sum()),
                  recovered_at_injected_period=int(plan.recovered.sum()))
    snapshot = folder / "recovery_summary.json"
    tmp = snapshot.with_suffix(".tmp")
    tmp.write_text(json.dumps(counts, indent=2) + "\n")
    tmp.replace(snapshot)
    lines = ["# Stitched injection calibration", "",
             f"{status} as of {timestamp}. Of {len(plan):,} planned trials on "
             f"{plan.tic_id.nunique()} hosts, {done} succeeded, {failed} failed and {pending:,} are pending.",
             "", "Each trial injects a transit train into the masked, cached two-minute SPOC flux "
             "before the blind Quicklook search. A recovery requires a blind peak at the injected "
             f"orbital period with SDE ≥ {sde_min:g} and a vetted timing signal at that period.", "",
             "| Injected TTV semi-amplitude | Planned | Successful | Failed | Pending | "
             "Any vetted flag / successful | Recovered at injected period / successful |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for amp, trials in plan.groupby("amplitude_min", sort=True):
        n = int(trials.successful.sum())
        flags = f"{trials.flagged.sum()}/{n}" if n else "—"
        recovered = f"{trials.recovered.sum()}/{n}" if n else "—"
        lines.append(f"| {amp:g} min | {len(trials)} | {n} | {trials.failed.sum()} | "
                     f"{trials.pending.sum()} | {flags} | {recovered} |")
    lines.extend(["", "The 0-minute trials are constant-period controls. A timing detection "
                  "in that group is a false alarm for the injection. Rates use successful trials "
                  "and can change as the remaining periods, depths and hosts are processed. Some trials were run early for their large sampled timing ranges.", "",
                  "[Saved-fit counts](recovery_summary.json) · [Seeded trial plan](injection_plan.csv) · [Cached sector products]"
                  "(../discovery_coverage/calibration_spoc_products.csv) · [Counts by injected signal]"
                  "(recovery_by_bin.csv) · [Observing conditions](recovery_by_observing_conditions.csv) · "
                  "[Per-trial timing accuracy, first unmet recovery criterion and vetting flags](timing_recovery.csv) · [Flagged trials and controls](flagged_trials.csv)", "",
                  "In the per-trial table, `n_timed` counts measured mid-times and `sampled_injected_epochs` "
                  "counts injected transits with data during transit. `matched_epochs` counts distinct injected "
                  "transits with a measured mid-time within half the injected duration. Compare matches with both "
                  "denominators to assess timing coverage when the blind period is close to the injected orbit. "
                  "Blank epoch counts indicate unavailable measurements.", "",
                  f"Quicklook revision `{SEARCH_REVISION}`. Per-host directories hold the trial JSON "
                  "and logs. A completed matched control also has figures under `no_injection/`."])
    range_check = folder / "TIC151284882/historical_period_range_trial_03.json"
    if range_check.is_file():
        check = json.loads(range_check.read_text())
        lines.extend(["", f"For TIC 151284882 the strongest TLS peak was at {check['control_best_days']:.3f} days "
                      f"before injection and {check['full_best_days']:.3f} days after injection. The maximum "
                      f"power within 1% of three days rose from {check['control_window_3d']['best_power']:.2f} "
                      f"to {check['injected_window_max_power']:.2f}. Within the historical 1–20 day search "
                      f"range, the strongest point in the injected native spectrum was at "
                      f"{check['restricted_best_days']:.5f} days (power {check['restricted_best_power']:.2f}, "
                      "using the full-grid normalization). [Period range comparison]"
                      "(TIC151284882/historical_period_range_trial_03.json) · [Uninjected periodogram]"
                      "(TIC151284882/no_injection/blind_tls.png)"])
    control_case = "TIC259230140/constant_3000ppm.md"
    if (folder / control_case).is_file():
        lines.extend(["", "For TIC 259230140 the second 3-day, 3,000 ppm constant-period draw "
                      "passed final TTV vetting at the injected orbit. "
                      f"[Both draws and sector omission tests]({control_case})"])
    historical_pairs = "constant_3d_1000ppm_historical_comparison.csv"
    if (folder / historical_pairs).exists():
        lines.extend(["", f"[Paired historical and native Quicklook outcomes]({historical_pairs}) "
                      "cover the completed 3-day, 1,000 ppm constant-period injections."])
    if (folder / "historical_recovery_by_bin.csv").exists():
        lines.extend(["", "[Historical and native recovery by injection condition](historical_recovery_by_bin.csv) "
                      "uses successful draws shared by the two runs. The historical timing search used the "
                      "injected ephemeris. Native Quicklook timed the orbit selected by its search. "
                      "[Paired decisions by host and draw](historical_recovery_by_trial.csv)"])
        paired_counts = pd.read_csv(folder / "historical_recovery_by_bin.csv")
        complete_cells = paired_counts[paired_counts.paired.eq(paired_counts.planned)]
        if not complete_cells.empty:
            lines.extend(["", "### Conditions with all planned historical and native trials paired", "",
                          "Counts are trials. At zero timing amplitude, a vetted timing signal at the "
                          "injected period is a false alarm.", "",
                          "| Orbit (days) | Depth (ppm) | TTV (min) | Trials | Orbit historical | Orbit native | "
                          "Orbit and timing historical | Orbit and timing native |",
                          "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"])
            for c in complete_cells.itertuples():
                lines.append(f"| {c.period:g} | {c.depth * 1e6:,.0f} | {c.amplitude_min:g} | {c.paired} | "
                             f"{c.historical_orbit} | {c.native_orbit} | {c.historical_end_to_end} | "
                             f"{c.native_end_to_end} |")
    if (folder / "shallow_injection_losses.md").exists():
        lines.extend(["", "[Where the 3-day, 1,000 ppm TTV injections were lost]"
                      "(shallow_injection_losses.md) compares both timing amplitudes on the same 40 hosts."])
    if (folder / "shallow_competing_periods.csv").exists():
        lines.extend(["", refresh_competing_periods(folder, plan)])
    if (folder / "rotation_replay_3d_1000ppm_10min.csv").exists():
        lines.extend(["", "For the two raw detections rejected by the rotation veto in the first "
                      "39 completed 3-day, 1,000 ppm, 10-minute draws, the "
                      "[paired rotation measurements](rotation_replay_3d_1000ppm_10min.csv) "
                      "compare the same masked cadences before and after injection."])
    if (folder / "rotation_blind_mask_constant_controls.csv").exists():
        lines.extend(["", "Masking one blind TLS duration on either side of each predicted transit "
                      "before GLS cleared the rotation veto for TIC 259230140 in both the 10-minute "
                      "TTV injection and a constant-period control with a raw timing flag. For "
                      "TIC 460205581 the veto persisted in both trials. These checks evaluated only "
                      "the rotation criterion. [Variable-timing injections](rotation_blind_transit_mask_replay.csv) "
                      "· [Constant-period injections](rotation_blind_mask_constant_controls.csv)"])
    if (folder / "recovered_modulation_periods.csv").exists():
        lines.extend(["", "A separate fit to vetted injected-period recoveries with at least six timed epochs estimates "
                      "the modulation period and phase using the measured midtimes and formal errors. "
                      "Each trial fits a linear ephemeris plus sine and cosine at each frequency, "
                      "from one cycle per measured baseline to one cycle per two fitted orbital periods. "
                      "The [lowest chi-square fits among period aliases and search boundaries](recovered_modulation_periods.csv) "
                      "include the injected modulation period for comparison. These fits are conditional "
                      "on successful trials with sufficient timing coverage."])
    for r in plan.loc[plan.failed].itertuples():
        stem = f"TIC{r.tic_id}/trial_{r.trial_index:02}"
        lines.append(f"\nFailed trial {r.trial_index} for TIC {r.tic_id}. [Result]({stem}.json) · [Log]({stem}.log)")
    lines.extend(["", "Refresh this checkpoint from disk with "
                  "`scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_batch calibration-report`.", ""])
    tmp = folder / "README.md.tmp"
    tmp.write_text("\n".join(lines))
    tmp.replace(folder / "README.md")


def control_report():
    """Keep per-planet period recovery separate from the host-level TTV flag rate."""
    from ttvsurvey.recovery import classify_period

    pairs = pd.read_csv(RESULTS_DIR/"observed_controls/controls.csv", dtype={"control_tic_id":str})
    pairs = pairs.dropna(subset=["control"])
    manifest = pd.read_csv(CONTROL_OUTPUT / "spoc_products.csv", dtype={"tic_id": str})
    product_lists = manifest.sort_values("sector").groupby("tic_id").product.agg(list)
    rows = []
    for tic in sorted(set(pairs.control_tic_id)):
        path = CONTROL_OUTPUT / f"TIC{tic}" / "blind.json"
        row = json.loads(path.read_text()) if path.exists() else {"status":"pending"}
        reason = row.get("error", "")
        figures = row.get("figures", [])
        if row["status"] == "ok":
            if (row.get("tic_id") != tic or row.get("products") != product_lists.get(tic)
                    or row.get("quicklook_revision") != SEARCH_REVISION):
                reason = "Saved fit has different inputs or Quicklook revision"
            elif (not row.get("all_figures_requested") or not figures
                  or not all((path.parent / name).is_file() for name in figures)):
                reason = "Saved fit is missing requested figures"
            if reason:
                row = {"status": "pending"}
        rows.append(dict(control_tic_id=tic, status=row["status"], reason=reason,
                         figures=" ".join(f"TIC{tic}/{name}" for name in figures) if row["status"] == "ok" else "",
                         found_period=row.get("found_period"), timing_period=row.get("timing_period"),
                         raw=row.get("raw_detected"), vetted=row.get("vetted"), n_timed=row.get("n_timed")))
    hosts = pd.DataFrame(rows)
    planets = pairs[["benchmark","control","control_tic_id","control_pl_orbper"]].merge(
        hosts,on="control_tic_id",validate="many_to_one")
    planets["period_class"] = [classify_period(r.found_period,r.control_pl_orbper) if r.status=="ok"
                               else "" for r in planets.itertuples()]
    planets["timing_period_class"] = [
        classify_period(r.timing_period, r.control_pl_orbper)
        if r.status == "ok" and pd.notna(r.timing_period) and r.n_timed > 0 else ""
        for r in planets.itertuples()]
    orbit_path = CONTROL_OUTPUT / "catalog_orbits.csv"
    if orbit_path.is_file():
        orbits = pd.read_csv(orbit_path, dtype={"tic_id": str})
        observed = hosts.loc[hosts.status.eq("ok"), ["control_tic_id", "found_period"]]
        same_host = orbits.merge(observed, left_on="tic_id", right_on="control_tic_id", validate="many_to_one")
        matches = same_host.loc[[classify_period(r.found_period, r.period_days) == "P"
                                 for r in same_host.itertuples()]]
        companions = matches.groupby("tic_id").planet.agg(list).to_dict()
        planets["other_catalog_period_matches"] = [
            " | ".join(name for name in companions.get(r.control_tic_id, []) if name != r.control)
            for r in planets.itertuples()]
    planets.to_csv(CONTROL_OUTPUT/"per_planet.csv",index=False)
    counts = dict(planned_hosts=len(hosts), planned_planets=len(planets), completed_hosts=int(hosts.status.eq("ok").sum()),
                  failed_hosts=int(hosts.status.eq("failed").sum()), pending_hosts=int(hosts.status.eq("pending").sum()),
                  timed_hosts=int(hosts.n_timed.fillna(0).gt(0).sum()), raw_ttv_hosts=int(hosts.raw.eq(True).sum()),
                  vetted_ttv_hosts=int(hosts.vetted.eq(True).sum()),
                  timed_at_catalog_period=int(planets.timing_period_class.eq("P").sum()),
                  vetted_at_catalog_period=int((planets.timing_period_class.eq("P") & planets.vetted.eq(True)).sum()),
                  planets_at_catalog_period=int(planets.period_class.eq("P").sum()),
                  planets_at_period_alias=int(planets.period_class.str.startswith("alias ").sum()))
    available = int(hosts.status.isin(["ok", "failed"]).sum())
    planned = counts["planned_hosts"]
    completed = counts["completed_hosts"]
    processed_planets = int(planets.status.eq("ok").sum())
    counts.update(planned_trials=planned, results_available=available, successful=completed,
                  failed=counts["failed_hosts"], vetted=counts["vetted_ttv_hosts"],
                  hosts_with_all_products=sum(all(pd.notna(items)) for items in product_lists),
                  processed_planets=processed_planets)
    for filename in ("control_summary.json", "summary.json"):
        (CONTROL_OUTPUT / filename).write_text(json.dumps(counts, indent=2) + "\n")
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    state = "Partial" if counts["pending_hosts"] else "Finished"
    lines = ["# Matched two-minute SPOC controls", "",
             f"{state} as of {stamp}. Native Quicklook completed {completed}/{planned} control hosts. "
             f"{counts['failed_hosts']} failed and {counts['pending_hosts']} are pending. "
             f"The input manifest lists {manifest['product'].notna().sum():,}/{len(manifest):,} sector products.", "",
             f"Quicklook timed transits on {counts['timed_hosts']}/{completed} completed hosts. "
             f"Raw TTV flags occurred on {counts['raw_ttv_hosts']}/{completed} and vetted flags on "
             f"{counts['vetted_ttv_hosts']}/{completed}." if completed else "No control host has completed.", "",
             f"Completed hosts cover {processed_planets}/{len(planets)} matched planet rows. "
             f"{counts['planets_at_catalog_period']} match the catalog orbit within 1% and "
             f"{counts['planets_at_period_alias']} match an orbital alias.", "",
             f"Quicklook revision `{SEARCH_REVISION}`. Each blind search uses `ql run --ttv-search` "
             "on all available two-minute SPOC sectors for the control host. "
             "[Matched catalog](../../results/observed_controls/controls.csv) · [Sector products](spoc_products.csv) "
             "· [Planet outcomes, figures and errors](per_planet.csv) · [Counts](summary.json)", "",
             "Refresh with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_batch controls-report`.", ""]
    if counts["timed_at_catalog_period"]:
        lines.extend([f"Of {counts['timed_at_catalog_period']} completed planet rows with events timed "
                      f"at the designated orbit, {counts['vetted_at_catalog_period']} passed final TTV vetting.", ""])
    if orbit_path.is_file() and processed_planets:
        other_only = planets.period_class.ne("P") & planets.other_catalog_period_matches.ne("")
        lines.extend([f"On {int(other_only.sum())}/{processed_planets} completed planet rows, the blind peak "
                      "missed the designated orbit and matched a different cataloged planet on the same TIC "
                      "within 1%. A companion match is recorded separately in the planet outcomes. "
                      "[Orbits on all control hosts](catalog_orbits.csv) come from the 2026-12-03 "
                      "NExScI transiting-planet snapshot.", ""])
    if (CONTROL_OUTPUT / "transit_mask_comparison.csv").is_file():
        lines.extend(["Four control hosts also appear in the injection calibration. Their "
                      "[paired blind fits](transit_mask_comparison.csv) compare the original photometry "
                      "with the same sector products after masking known transits, before any injection.", ""])
    sectors = hosts.control_tic_id.map(manifest.groupby("tic_id").sector.nunique()).fillna(0)
    lines.extend(["| Sectors per host | Planned hosts | Completed hosts | Vetted flags on completed hosts |",
                  "| --- | ---: | ---: | ---: |"])
    for label, selected in (("0", sectors.eq(0)), ("1", sectors.eq(1)), ("2", sectors.eq(2)),
                            ("3 or more", sectors.ge(3))):
        if selected.any():
            done = hosts[selected & hosts.status.eq("ok")]
            lines.append(f"| {label} | {selected.sum()} | {len(done)} | {done.vetted.eq(True).sum()} |")
    lines.append("")
    single = hosts[hosts.control_tic_id.isin(product_lists[product_lists.str.len().eq(1)].index)]
    if len(single):
        planets_single = planets[planets.control_tic_id.isin(single.control_tic_id) & planets.status.eq("ok")]
        lines.extend([f"The single-sector subset has {single.status.eq('ok').sum()}/{len(single)} completed hosts. "
                      f"{planets_single.period_class.eq('P').sum()}/{len(planets_single)} completed planet rows "
                      "match the catalog period." if len(planets_single) else
                      f"The single-sector subset has 0/{len(single)} completed hosts.", ""])
    if completed:
        lines.extend(["### Completed host fits", "", "| TIC | Timed transits | Diagnostics |", "| --- | ---: | --- |"])
        for host in hosts.loc[hosts.status.eq("ok")].itertuples():
            links = " · ".join(f"[{Path(name).stem.removeprefix('blind_')}]({name})"
                               for name in host.figures.split())
            for filename, label in (("sector_timing.csv", "per-sector timing tests"),
                                    ("variability.md", "variability phase check")):
                diagnostic = Path(f"TIC{host.control_tic_id}") / filename
                if (CONTROL_OUTPUT / diagnostic).is_file():
                    links += f" · [{label}]({diagnostic})"
            lines.append(f"| [{host.control_tic_id}](TIC{host.control_tic_id}/blind.json) | "
                         f"{int(host.n_timed)} | {links} |")
        lines.append("")
    (CONTROL_OUTPUT / "README.md").write_text("\n".join(lines))
    return counts


def run(kind, workers, timeout, manifest):
    table = pd.read_csv(manifest, dtype={"tic_id": str})
    if kind == "discovery":
        from ttvsurvey.spoc_prefetch import published_availability
        availability = published_availability(table)
        table = table[availability.ne("absent_from_sector_manifest")]
    complete = table["product"].notna().groupby(table.tic_id).all()
    tics = list(complete[complete].index)
    n_trials = 36 if kind == "calibration" else 1
    folder = RUN_OUTPUTS[kind]
    folder.mkdir(exist_ok=True)
    if kind == "calibration":
        from ttvsurvey.step_injection import select_hosts
        intended = set(select_hosts()[0])
    elif kind == "controls":
        intended = control_hosts()
    else:
        intended = set(pd.read_csv(OUTPUT / "hosts_under_1gyr.csv", dtype={"tic_id":str}).tic_id)
    if set(tics) - intended:
        raise ValueError("Manifest includes targets outside the intended population")
    # Freeze each host's inputs before the first worker starts. The shared
    # download manifest can be updated while a long batch is in flight.
    manifest_paths = {}
    ordered_products = {}
    complete_rows = table[table.tic_id.isin(tics)].sort_values(["tic_id", "sector"])
    for tic, entries in complete_rows.groupby("tic_id"):
        if entries.sector.duplicated().any():
            raise ValueError(f"Duplicate sector in manifest for TIC {tic}")
        target = folder / f"TIC{tic}"
        target.mkdir(exist_ok=True)
        path = target / "input_products.csv"
        tmp = path.with_suffix(".tmp")
        entries.to_csv(tmp, index=False)
        tmp.replace(path)
        manifest_paths[tic] = path
        ordered_products[tic] = entries["product"].tolist()
    jobs = [(kind, tic, index, manifest_paths[tic], ordered_products[tic], timeout)
            for index in range(n_trials) for tic in tics]
    summary = dict(planned_hosts=len(intended), hosts_with_all_products=len(tics),
                   planned_trials=len(intended)*n_trials, results_available=0,
                   successful=0, failed=0, vetted=0)
    if kind == "calibration":
        pending = []
        for job in jobs:
            _, tic, index, _, products, _ = job
            prior = cached_result(folder / f"TIC{tic}" / f"trial_{index:02}.json", kind, products)
            if prior is None:
                pending.append(job)
                continue
            summary["results_available"] += 1
            summary["successful"] += 1
            summary["vetted"] += bool(prior.get("vetted", False))
        jobs = pending

    def save():
        path = folder / ("batch_progress.json" if kind in ("controls", "discovery") else "summary.json")
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(summary, indent=2) + "\n")
        tmp.replace(path)
    save()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_one, job) for job in jobs]
        for future in as_completed(futures):
            row = future.result()
            summary["results_available"] += 1
            summary["successful" if row["status"] == "ok" else "failed"] += 1
            summary["vetted"] += bool(row.get("vetted", False))
            save()
            if kind == "controls" and summary["results_available"] % 10 == 0:
                control_report()
            if kind == "calibration" and summary["results_available"] % len(tics) == 0:
                calibration_bins(folder, intended)
    if kind == "calibration" and not jobs:
        calibration_bins(folder, intended)
    if kind == "controls":
        summary = control_report()
    if kind == "discovery":
        from ttvsurvey.discovery_coverage import stitched_coverage
        stitched_coverage()
    print(json.dumps(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=[*RUN_OUTPUTS, "calibration-report", "controls-report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--timeout", type=int, default=3600)
    parser.add_argument("--products", type=Path)
    args = parser.parse_args()
    if not 1 <= args.workers <= min(30, len(os.sched_getaffinity(0))):
        parser.error("workers must fit CPU affinity")
    if args.kind == "controls-report":
        control_report()
    elif args.kind == "calibration-report":
        from ttvsurvey.step_injection import select_hosts
        from ttvsurvey.modulation_recovery import run as measure_modulation
        measure_modulation()
        calibration_bins(RUN_OUTPUTS["calibration"], select_hosts()[0])
    else:
        manifest = "calibration_spoc_products.csv" if args.kind == "calibration" else "spoc_products.csv"
        run(args.kind, args.workers, args.timeout, args.products or (CONTROL_OUTPUT if args.kind == "controls" else OUTPUT) / manifest)
