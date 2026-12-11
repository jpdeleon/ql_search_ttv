"""Compare completed Agol runs at fixed photometry, cadence and planet denominator."""
import json
from itertools import combinations

import numpy as np
import pandas as pd

from ttvsurvey.config import ROOT

METHODS = ("biweight", "gp", "gp-joint")


def compare(before, after):
    before, after = (t.set_index("planet_id", verify_integrity=True).sort_index() for t in (before, after))
    cols = ["system", "tic_id", "author", "sectors", "ttv_flag"]
    pd.testing.assert_frame_equal(before[cols], after[cols])
    flagged = before.ttv_flag.eq(1)
    rows = []
    for method in METHODS:
        cols = [method + "_" + field for field in ("status", "n_native", "n_input")]
        pd.testing.assert_frame_equal(before[cols], after[cols], check_dtype=False)
        if not after.loc[flagged, method + "_status"].eq("ok").all():
            raise ValueError("Flagged planets have incomplete results")
        for metric in ("benchmark_pass", "vetted"):
            column = method + "_" + metric
            left, right = before.loc[flagged, column], after.loc[flagged, column]
            if not (left.isin([True, False]).all() and right.isin([True, False]).all()):
                raise ValueError(f"Missing or invalid decision in {column}")
            gains, losses = right.index[right & ~left], left.index[left & ~right]
            rows.append(dict(method=method, decision=metric, flagged=len(left),
                             before=int(left.sum()), after=int(right.sum()),
                             change_percentage_points=100*(int(right.sum())-int(left.sum()))/len(left),
                             gained="; ".join(gains), lost="; ".join(losses)))
    return pd.DataFrame(rows)


def compare_methods(table):
    """Pair decisions on flagged planets, then on hosts with any flagged planet recovered."""
    planets = table.loc[table.ttv_flag.eq(1)].set_index("planet_id", verify_integrity=True)
    if planets.tic_id.isna().any():
        raise ValueError("Cannot pair benchmark hosts without TIC IDs")
    rows = []
    for metric in ("benchmark_pass", "vetted"):
        flags = planets[[f"{m}_{metric}" for m in METHODS]].copy()
        flags.columns = METHODS
        if not flags.isin([True, False]).all().all():
            raise ValueError(f"Incomplete benchmark decisions for {metric}")
        hosts = flags.groupby(planets.tic_id).any()
        for unit, pairs in (("planet", flags), ("host", hosts)):
            for first, second in combinations(METHODS, 2):
                a, b = pairs[first], pairs[second]
                rows.append(dict(decision=metric, unit=unit, first=first, second=second,
                                 total=len(pairs), both=int((a & b).sum()), neither=int((~a & ~b).sum()),
                                 first_only=int((a & ~b).sum()), second_only=int((~a & b).sum()),
                                 first_only_ids="; ".join(map(str, pairs.index[a & ~b])),
                                 second_only_ids="; ".join(map(str, pairs.index[~a & b]))))
    return pd.DataFrame(rows)


def compare_empirical_null(before, after):
    """Measure coverage, paired changes, and losses of the reported empirical FAP."""
    left = before.set_index("planet_id", verify_integrity=True).sort_index()
    right = after.set_index("planet_id", verify_integrity=True).reindex(left.index)
    rows = []
    for method in METHODS:
        column = method + "_null_fap"
        for name, use in [("all observed",left[method+"_status"].eq("ok")),
                          ("archive flagged",left.ttv_flag.eq(1))]:
            a, b = left.loc[use,column], right.loc[use,column]
            finite_a, finite_b = np.isfinite(a), np.isfinite(b)
            if not a[finite_a].between(0,1).all() or not b[finite_b].between(0,1).all():
                raise ValueError(f"Invalid empirical FAP in {column}")
            paired = finite_a & finite_b
            delta = (a[paired]-b[paired]).abs()
            rows.append(dict(method=method,sample=name,planets=int(use.sum()),
                             finite_before=int(finite_a.sum()),finite_after=int(finite_b.sum()),
                             gained="; ".join(a.index[finite_b & ~finite_a]),
                             lost="; ".join(a.index[finite_a & ~finite_b]),
                             changed="; ".join(delta.index[delta.gt(1e-12)]),
                             max_absolute_change=delta.max()))
    return pd.DataFrame(rows)


def write_report(folder, changes, table, nulls=None):
    """Describe the matched sample and every change of verdict after validation."""
    lines = ["# Agol recovery after Quicklook #112", "",
             "Both revisions used the same frozen observations, 30-minute bins, catalog "
             "ephemerides, and 20 null injections. The pre-merge revision was "
             "`d497f2635ce1`. The post-merge revision was `64fbc0814b43`.", "",
             "The [archived runtime patch](benchmark_runtime.patch) reduces the GLS frequency batch size "
             "and makes the river plot draw its O−C panel when timing residuals exist. "
             "To reproduce the post-merge figures, apply that patch to the clean post-merge checkout "
             "under `runs/post112/quicklook/`, then run "
             "`PYTHONPATH=runs/post112/quicklook MPLBACKEND=Agg MEMORY_PER_CPU_GB=6 scripts/limits.sh 1 "
             ".venv-null/bin/python -m ttvsurvey.agol_rebenchmark --post112 --figures --workers 1`.", "",
             "The Wōtan GP fits used `--flatten-method gp --gp-kernel squared_exp --gp-kernel-size 1`. "
             "Quicklook passed that squared-exponential kernel to Wōtan with no transit-training mask. "
             "The `gp-joint` fits used a separate rotation GP. All methods retained the target transits "
             "and used `--custom-ephem --ttv-search` with the catalog ephemeris. "
             "Enabling `--mask-ephem` in this revision removes masked cadences from the raw light curve "
             "before timing. A transit-masked, simple exponential-kernel GP therefore has no measured "
             "recovery rate in this comparison. "
             "[Supported kernels](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/cli/app.py#L39) · "
             "[Ephemeris masking](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/tql.py#L592) · "
             "[Wōtan arguments](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/tql.py#L2190)", "",
             "The table covers all 94 archive-flagged planets. Survey recovery uses the "
             "planet or visit route. Native vetting uses Quicklook’s final detection flag.", "",
             "| Method | Decision | Before | After | Change (percentage points) | Gained | Lost |",
             "|---|---|---|---|---:|---|---|"]
    labels = {"benchmark_pass": "Survey recovery", "vetted": "Native vetting"}
    for r in changes.itertuples():
        before = f"{r.before}/{r.flagged} ({100*r.before/r.flagged:.1f}%)"
        after = f"{r.after}/{r.flagged} ({100*r.after/r.flagged:.1f}%)"
        lines.append(f"| {r.method} | {labels[r.decision]} | {before} | {after} | "
                     f"{r.change_percentage_points:+.1f} | {r.gained or 'None'} | {r.lost or 'None'} |")
    flagged = table.loc[table.ttv_flag.eq(1)]
    historical = flagged.original_pass
    current = flagged[[f"{method}_benchmark_pass" for method in METHODS]].any(axis=1)
    current_only = sorted(flagged.loc[current & ~historical, "planet_id"])
    missing = table.loc[table.biweight_status.eq("no_light_curve"), "planet_id"].tolist()
    lines.extend(["", f"Of {len(table)} planets, {len(table)-len(missing)} had usable photometry "
                  f"for all three methods. The frozen cache had no light curve for {', '.join(missing)}.",
                  "", f"The historical native-cadence reduction recovered {historical.sum()}/{len(flagged)} "
                  f"({historical.mean():.1%}). At 30-minute cadence the three methods together recovered "
                  f"{current.sum()}/{len(flagged)} ({current.mean():.1%}). "
                  f"Both reductions recovered {(current & historical).sum()} planets, the historical reduction "
                  f"alone recovered {(historical & ~current).sum()}, and the 30-minute methods alone recovered "
                  f"{len(current_only)} ({', '.join(current_only) or 'none'}). "
                  f"Both missed {(~historical & ~current).sum()}. The cadence and reduction changed together, "
                  "so this comparison cannot isolate a software-revision effect.", "",
                  "[Per-planet decisions](agol2025_quicklook.csv) · [Paired counts](paired_recovery.csv) · [Method overlap by planet and host](paired_methods.csv)"])
    timed = flagged[[f"{method}_n_timed" for method in METHODS]]
    if not timed.ge(0).all().all():
        raise ValueError("Missing or negative transit count for a flagged planet")
    zero_all = timed.eq(0).all(axis=1).sum()
    lines.extend(["", "## Timing coverage at 30-minute cadence", "",
                  f"All {len(flagged)} archive-flagged planets had usable photometry. "
                  f"For {zero_all}/{len(flagged)}, all three methods returned zero timed transits.", "",
                  "| Method | Zero timed transits | 1–2 timed transits | 3+ timed transits |",
                  "| --- | ---: | ---: | ---: |"])
    for method in METHODS:
        counts = timed[f"{method}_n_timed"]
        lines.append(f"| {method} | {counts.eq(0).sum()} | {counts.between(1, 2).sum()} | "
                     f"{counts.ge(3).sum()} |")
    gp = flagged.gp_benchmark_pass.eq(True)
    joint = flagged["gp-joint_benchmark_pass"].eq(True)
    lines.extend(["", "## Where the two GP methods disagree", "",
                  f"Both methods recovered {(gp & joint).sum()} planets. Wōtan GP alone recovered "
                  f"{(gp & ~joint).sum()}, GP-joint alone recovered {(joint & ~gp).sum()}, and "
                  f"{(~gp & ~joint).sum()} passed neither. Their union recovered {(gp | joint).sum()}/{len(flagged)}. "
                  "The table lists survey decisions with the number of timed transits, the timing p-value "
                  "after dropping the worst transit, and median transit signal-to-noise.", "",
                  "| Planet | Recovered by | Wōtan GP epochs / p / S/N | GP-joint epochs / p / S/N |",
                  "| --- | --- | --- | --- |"])
    for _, row in flagged.loc[gp != joint].sort_values("planet_id").iterrows():
        cells = []
        for method in ("gp", "gp-joint"):
            p = row[f"{method}_robust_p"]
            probability = f"{p:.3g}" if pd.notna(p) else "unavailable"
            cells.append(f"{int(row[f'{method}_n_timed'])} / {probability} / {row[f'{method}_median_snr']:.1f}")
        winner = "Wōtan GP" if row.gp_benchmark_pass else "GP-joint"
        lines.append(f"| {row.planet_id} | {winner} | {cells[0]} | {cells[1]} |")
    original = pd.read_csv(ROOT / "results/agol2025_timing.csv").set_index("planet_id", verify_integrity=True)
    sample = flagged.set_index("planet_id", verify_integrity=True)
    routes = original.loc[sample.index, ["planet_route_pass", "visit_route_pass"]].eq(True)
    if not routes.any(axis=1).equals(sample.original_pass):
        raise ValueError("Historical route decisions disagree with the frozen benchmark")
    routes.columns = ["historical_planet", "historical_visit"]
    for method in METHODS:
        routes[f"{method}_planet"] = sample[f"{method}_planet_route"].eq(True)
        routes[f"{method}_visit"] = sample[f"{method}_visit_route"].eq(True)
    native_planet = routes[[f"{m}_planet" for m in METHODS]].any(axis=1)
    native_visit = routes[[f"{m}_visit" for m in METHODS]].any(axis=1)
    native = native_planet | native_visit
    if not native.equals(sample[[f"{m}_benchmark_pass" for m in METHODS]].any(axis=1)):
        raise ValueError("Native route decisions disagree with the frozen benchmark")
    lost = sample.original_pass & ~native
    visit_only = routes.historical_visit & ~routes.historical_planet
    routes.to_csv(folder / "historical_route_comparison.csv")
    lines.extend(["", "## Recovery by timing route", "",
                  f"Of {lost.sum()} historical-only recoveries, {(lost & visit_only).sum()} passed only the "
                  "historical visit test. The historical planet route alone recovered the following among those losses: "
                  f"{', '.join(routes.index[lost & routes.historical_planet]) or 'none'}. "
                  f"The 30-minute methods recovered {native_visit.sum()}/{len(routes)} through the visit route.", "",
                  f"Using only the planet route on both reductions, the historical run recovered "
                  f"{routes.historical_planet.sum()}/{len(routes)}, and at least one of the three "
                  f"30-minute methods recovered {native_planet.sum()}/{len(routes)}. "
                  f"They shared {(routes.historical_planet & native_planet).sum()} planet-route recoveries. "
                  "The latter count combines three methods and the cadences differ. "
                  "[Decisions by planet, method and timing route](historical_route_comparison.csv)"])
    cadence_path = folder.parent / "agol_visit_cadence" / "visit_cadence.csv"
    if cadence_path.is_file():
        cadence = pd.read_csv(cadence_path).set_index("planet_id", verify_integrity=True)
        if set(cadence.index) == set(routes.index):
            cadence = cadence.loc[routes.index]
            if not cadence.native_pass.eq(routes.historical_visit).all():
                raise ValueError("Native visit replay differs from the historical decisions")
            lines.extend(["", f"Replaying the same historical visit test on the same flux recovered "
                          f"{cadence.native_pass.sum()}/{len(cadence)} at native cadence and "
                          f"{cadence.binned_pass.sum()}/{len(cadence)} after 30-minute binning. "
                          f"Of the historical recoveries, {visit_only.sum()} depended on the visit route alone. "
                          "This paired experiment isolates the effect of binning on that route. "
                          "[Paired visit fits](../agol_visit_cadence/README.md) · "
                          "[Transit-window sampling](../agol_visit_cadence/window_coverage.md)"])
    lines.extend(["", "## What survey issue #15 measured", "",
                  "The archived Agol result was 23/94 (24.5%) both before the issue work "
                  "(`9cb1b87`) and when PR #20 completed it (`7f06876`). The catalog, measured epochs, "
                  "timing results, Agol driver and discovery timing module were byte-for-byte identical "
                  "at those two revisions. The stored 23 recoveries therefore represent one measurement. "
                  "Issue #15 tested empirical vetting of flagged sectors and calibrated cross-sector searches. "
                  "It did not produce a second matched Agol measurement that could establish an improvement "
                  "in that rate. The paired Quicklook #112 measurements above are a separate experiment. "
                  "[Survey issue #15](https://github.com/jpdeleon/ql_search_ttv/issues/15) · "
                  "[Repository changes through PR #20](https://github.com/jpdeleon/ql_search_ttv/compare/9cb1b87...7f06876) · "
                  "[Survey outcomes](../../results/sector_gp/NOTES.md)"])
    if nulls is not None:
        lines.extend(["", "## Empirical false-alarm probability", "",
                      "| Method | Sample | Planets | Finite before | Finite after | Changed among paired finite values |",
                      "|---|---|---:|---:|---:|---:|"])
        for r in nulls.itertuples():
            changed = len(r.changed.split("; ")) if r.changed else 0
            lines.append(f"| {r.method} | {r.sample} | {r.planets} | {r.finite_before} | {r.finite_after} | {changed} |")
        lines.extend(["", "Each run requested 20 constant-period injections. The aggregate stores the "
                      "empirical FAP and final vetting decision. Individual off-phase control scores and "
                      "usability counts were outside the saved benchmark fields. "
                      "[Paired FAP coverage and changes](paired_null.csv)"])
    from ttvsurvey.step_timing import slug

    lines.extend(["", "## Figures for planets passing native vetting", "",
                  "Each linked PNG has a river diagram on the left and the measured timing residuals "
                  "with uncertainties on the right. The archive flag identifies membership in the "
                  "94-planet recovery denominator. Each method link gives its number of timed transits.", "",
                  "| Planet | Archive flagged | Biweight | GP | GP-joint |",
                  "| --- | --- | --- | --- | --- |"])
    for _, row in table.sort_values("planet_id").iterrows():
        if not any(row[f"{method}_vetted"] for method in METHODS):
            continue
        links = []
        for method in METHODS:
            if not row[f"{method}_vetted"]:
                links.append("—")
                continue
            path = folder / slug(row.planet_id) / f"{method}_river.png"
            n = int(row[f"{method}_n_timed"])
            links.append(f"[{n}]({path.relative_to(folder)})" if path.is_file() else f"{n} (figure missing)")
        lines.append(f"| {row.planet_id} | {'Yes' if row.ttv_flag == 1 else 'No'} | "
                     + " | ".join(links) + " |")
    path = folder / "rerun_comparison.md"
    tmp = path.with_suffix(".tmp")
    tmp.write_text("\n".join(lines)+"\n")
    tmp.replace(path)


def run():
    folders = [ROOT / "benchmarks" / name for name in ("agol_quicklook", "agol_quicklook_post112")]
    for folder in folders:
        summary = json.loads((folder / "summary.json").read_text())
        if summary["failures"] or summary["targets"] != 146 or summary["flagged_targets"] != 94:
            raise ValueError(f"Incomplete frozen benchmark in {folder}")
        for method in METHODS:
            for key, expected in (("completed", 145), ("no_light_curve", 1)):
                if summary["methods"][method][key] != expected:
                    raise ValueError(f"Unexpected {key} count for {method} in {folder}")
    frames = [pd.read_csv(folder / "agol2025_quicklook.csv", dtype={"tic_id": str}) for folder in folders]
    if any(len(t) != 146 or t.ttv_flag.eq(1).sum() != 94 for t in frames):
        raise ValueError("Aggregate table does not cover the frozen benchmark")
    changes = compare(*frames)
    compare_methods(frames[1]).to_csv(folders[1] / "paired_methods.csv", index=False)
    changes.to_csv(folders[1] / "paired_recovery.csv", index=False)
    nulls = compare_empirical_null(*frames)
    nulls.to_csv(folders[1] / "paired_null.csv", index=False)
    write_report(folders[1], changes, frames[1], nulls)
    print(changes.to_string(index=False))


if __name__ == "__main__":
    run()
