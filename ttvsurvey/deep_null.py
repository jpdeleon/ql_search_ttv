"""Deep conditional GP null for the individual-screen survivors of the sector survey."""
import argparse
import json
import math
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from quicklook import h5io
from quicklook.ttv_gp import make_gp_timer
from quicklook.ttv_null import _inject, _phase_distance, injection_phases, null_statistic
from quicklook.ttv_pipeline import NULL_SEED

from ttvsurvey import sector_gp_null as original
from ttvsurvey.config import RESULTS_DIR
from ttvsurvey.sector_gp_vet import FAP_CUT

OUT = RESULTS_DIR / "sector_gp" / "deep_null"


def evaluate(row, draw_limit=None, *, verify_archive=False):
    folder = original.RUNS / f"TIC{row.tic_id}" / f"s{row.sector:03}"
    product, = folder.glob("*_tls.h5")
    d = h5io.load(str(product))
    if d["ttv_source"] != "tls":
        raise ValueError("Expected the original blind TLS solution")
    period, t0, delta = d["period"], d["T0"], d["ttv_delta"]
    duration = float(np.median(d["ttv_durations"]))
    depth = float(np.median(d["ttv_depths"]))
    tested = float(d["ttv_null_statistic"])
    historic = np.asarray(d["ttv_null_injection_statistics"])
    if historic.shape != (original.INJECTIONS,):
        raise ValueError(f"Expected {original.INJECTIONS} archived null draws, found {historic.shape}")
    finite = np.isfinite(historic)
    original_fap = (1 + np.count_nonzero(historic[finite] <= tested)) / (1 + finite.sum())
    if not np.isclose(original_fap, row.ttv_null_fap, rtol=1e-12, atol=0):
        raise ValueError("Archived injections disagree with the original screening FAP")
    family = int(row.n_searches)
    # Predeclare the attempted draws, allowing for ~17% untimed injections.
    planned = math.ceil(1.2 * family / FAP_CUT)
    path = OUT / f"TIC{row.tic_id}_s{row.sector:03}.json"
    state = dict(tic_id=row.tic_id, sector=row.sector, family_size=family, planned=planned,
                 attempted=0, usable=0, exceedances=0, observed_statistic=tested,
                 status="running", reproduced_original=False)
    if not verify_archive and path.exists():
        state = json.loads(path.read_text())
        if (state["planned"],state["observed_statistic"]) != (planned,tested):
            raise ValueError("Archived trial or search family changed")
        if state["status"] != "running":
            return state
    timer, (t, f, e) = make_gp_timer(d["time_raw"],d["flux_raw"],d["err_raw"],period,t0,
                                      d["duration"],delta,d["exptime"]/86400)
    gap = delta + duration/2
    keep = _phase_distance(t, period, t0) > gap
    t, f, e = t[keep], f[keep], e[keep]
    phases = injection_phases(planned, period, gap + delta + duration, np.random.default_rng(NULL_SEED))
    if len(phases) != planned:
        raise ValueError("Requested phase draws unavailable")
    stop = planned if draw_limit is None else min(draw_limit, planned)
    if verify_archive:
        stop = len(historic)
    max_difference = 0.0
    for i in range(state["attempted"], stop):
        epoch = t0 + phases[i] * period
        injected = _inject(t, f, period, epoch, duration, depth)
        value = null_statistic(timer(t, injected, e, period, epoch))
        if i < len(historic):
            archived = historic[i]
            same_decision = (value <= tested) == (archived <= tested)
            if not same_decision or not np.isclose(value, archived, atol=1e-15, rtol=1e-6, equal_nan=True):
                raise ValueError(f"Archive replay mismatch at draw {i}: {value} vs {archived}")
            if np.isfinite(value):
                max_difference = max(max_difference, abs(value - archived))
        state["attempted"] += 1
        state["usable"] += int(np.isfinite(value))
        state["exceedances"] += int(np.isfinite(value) and value <= tested)
        state["reproduced_original"] = state["attempted"] >= len(historic)
        if verify_archive:
            continue
        remaining = planned - state["attempted"]
        # Most favorable final adjusted p if every remaining draw is usable
        # and none reaches the observed statistic. Early exit can only reject.
        bound = min(1, family * (1+state["exceedances"]) / (1+state["usable"]+remaining))
        state["best_possible_final_adjusted_p"] = bound
        if state["reproduced_original"] and bound > FAP_CUT:
            state["status"] = "cannot_pass_family_threshold"
        elif not remaining:
            state["status"] = "passes_conditional_family_threshold"
        if state["status"] != "running" or state["attempted"] % 10 == 0 or state["attempted"] == stop:
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(state, indent=2) + "\n")
            tmp.replace(path)
        if state["status"] != "running":
            break
    if verify_archive:
        return dict(tic_id=row.tic_id, sector=row.sector, archived=len(historic),
                    replayed=state["attempted"], usable=state["usable"], exceedances=state["exceedances"],
                    observed_statistic=tested, max_absolute_difference=max_difference)
    return state


def audit_phase_sampling():
    """Replay the phase draws through the saved report checkpoint without fitting transits."""
    summary = pd.read_csv(OUT / "summary.csv", dtype={"tic_id": str})
    rows = []
    for row in summary.dropna(subset=["attempted"]).sort_values(["tic_id", "sector"]).itertuples():
        folder = original.RUNS / f"TIC{row.tic_id}" / f"s{row.sector:03}"
        product, = folder.glob("*_tls.h5")
        data = h5io.load(str(product))
        duration = float(np.median(data["ttv_durations"]))
        period = float(data["period"])
        delta = data["ttv_delta"]
        gap = delta + duration / 2
        exclusion = gap + delta + duration
        width = 1 - 2 * exclusion / period
        planned, attempted = int(row.planned), int(row.attempted)
        draws = injection_phases(planned, period, exclusion, np.random.default_rng(NULL_SEED))
        prefix = injection_phases(attempted, period, exclusion, np.random.default_rng(NULL_SEED))
        if len(draws) != planned or not 0 < attempted <= planned:
            raise ValueError(f"Invalid phase sample for TIC {row.tic_id}")
        offsets = (prefix - exclusion / period) / width
        counts, _ = np.histogram(offsets, bins=np.linspace(0, 1, 11))
        rows.append(dict(tic_id=row.tic_id, sector=row.sector, attempted=attempted, planned=planned,
                         eligible_orbital_phase_fraction=width, exclusion_each_side_days=exclusion,
                         all_planned_offsets_distinct=len(np.unique(draws)) == planned,
                         checkpoint_matches_full_prefix=np.array_equal(prefix, draws[:attempted]),
                         min_draws_per_eligible_phase_decile=counts.min(),
                         max_draws_per_eligible_phase_decile=counts.max(),
                         largest_gap_fraction_of_eligible_range=np.diff(np.r_[0, np.sort(offsets), 1]).max(),
                         period_days=period, exposure_seconds=data["exptime"],
                         eligible_offset_span_seconds=width * period * 86400))
    pd.DataFrame(rows).to_csv(OUT / "phase_sampling_audit.csv", index=False)


def summarize(table):
    all_survivors = table[table.screen.eq("passes_screen")]
    states = [json.loads(p.read_text()) for p in OUT.glob("TIC*_s*.json")]
    columns = ["tic_id", "sector", "family_size", "planned", "attempted", "usable", "exceedances",
               "observed_statistic", "status", "reproduced_original", "best_possible_final_adjusted_p"]
    summary = all_survivors[["tic_id","sector"]].merge(
        pd.DataFrame(states, columns=columns), on=["tic_id","sector"], how="left", validate="one_to_one")
    summary["status"] = summary.status.fillna("pending")
    tmp = OUT / f"summary.{os.getpid()}.tmp"
    summary.to_csv(tmp, index=False)
    tmp.replace(OUT / "summary.csv")
    counts = summary.status.value_counts()
    passed = counts.get("passes_conditional_family_threshold", 0)
    excluded = counts.get("cannot_pass_family_threshold", 0)
    remaining = len(summary) - passed - excluded
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = ["# Single-sector GP false-alarm calibration", "",
             f"As of {stamp}, {passed}/{len(summary)} candidate sectors pass the conditional "
             f"survey-wide threshold, {excluded}/{len(summary)} cannot pass, and {remaining} await a final decision.",
             "", "Each trial injects a constant-period transit into the masked photometry. An exceedance "
             "is a usable draw with a null statistic at least as extreme as the observed one. "
             "The search-family correction uses the full number of searches recorded for each candidate. "
             "A candidate stops early when even zero further exceedances cannot give an adjusted "
             f"p-value at or below {FAP_CUT:g}.", "",
             "| TIC | Sector | Attempted | Usable | Exceedances | Decision |",
             "| --- | ---: | ---: | ---: | ---: | --- |"]
    labels = {"pending":"Pending", "running":"In progress", "cannot_pass_family_threshold":"Cannot pass",
              "passes_conditional_family_threshold":"Pass"}
    for r in summary.fillna(0).itertuples():
        lines.append(f"| {r.tic_id} | {r.sector} | {int(r.attempted):,} | {int(r.usable):,} | "
                     f"{int(r.exceedances)} | {labels[r.status]} |")
    if (OUT / "phase_sampling_audit.csv").exists():
        lines.extend(["", "For TIC 175604551 in sector 88 the entire allowed injection offset spans "
                      "86.4 seconds (0.130% of the orbit), shorter than a 120-second exposure. "
                      "More draws refine the conditional probability within that interval. "
                      "Phases outside it remain untested. [Sampling audit for all ten sectors]"
                      "(phase_sampling_audit.csv). Reproduce the table from the saved summary with "
                      "the same command below using `--phase-audit`."])
    lines.extend(["", "[Original screen](../empirical_vetted.csv) · [Detailed counts and final "
                  "p-value bounds](summary.csv) · [Original injection replay](archive_replay.csv)", "",
                  f"Quicklook revision `{original.QUICKLOOK_NULL_REVISION}`. Refresh the checkpoint with "
                  "`PYTHONPATH=runs/null/quicklook scripts/limits.sh 1 .venv-null/bin/python "
                  "-m ttvsurvey.deep_null --report-only`.", ""])
    tmp = OUT / f"README.{os.getpid()}.tmp"
    tmp.write_text("\n".join(lines))
    tmp.replace(OUT / "README.md")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tic")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--report-only", action="store_true", help="Summarize saved checkpoints without evaluating any draws")
    mode.add_argument("--phase-audit", action="store_true", help="Audit the saved summary using the pinned phase sampler")
    mode.add_argument("--verify-archive", action="store_true", help="Replay only the original injections without changing deep-null checkpoints")
    mode.add_argument("--draw-limit", type=int, help="Checkpoint after this many cumulative draws per survivor")
    args = parser.parse_args()
    original.check_null_revision()
    from importlib.util import find_spec
    from pathlib import Path
    if not Path(find_spec("quicklook").origin).resolve().is_relative_to(original.CLONES["null"].resolve()):
        parser.error("use the frozen sector-survey Quicklook checkout")
    OUT.mkdir(exist_ok=True)
    table = pd.read_csv(RESULTS_DIR / "sector_gp" / "empirical_vetted.csv", dtype={"tic_id":str})
    survivors = table[table.screen.eq("passes_screen")]
    if args.tic:
        survivors = survivors[survivors.tic_id.eq(args.tic)]
    if survivors.empty:
        parser.error("No matching individual-screen survivor")
    if args.report_only:
        summarize(table)
    elif args.phase_audit:
        audit_phase_sampling()
    elif args.verify_archive:
        audit = pd.DataFrame(evaluate(row, verify_archive=True) for row in survivors.itertuples())
        name = f"archive_replay_TIC{args.tic}.csv" if args.tic else "archive_replay.csv"
        audit.to_csv(OUT / name, index=False)
        print(audit.to_string(index=False))
    else:
        for row in survivors.itertuples():
            print(evaluate(row, args.draw_limit), flush=True)
            summarize(table)
