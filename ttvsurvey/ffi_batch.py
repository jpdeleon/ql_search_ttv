"""Search a published FFI inventory serially, resuming complete host/pipeline groups."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from datetime import datetime, timezone
import json
import os
import multiprocessing
from pathlib import Path
import sqlite3

import pandas as pd

from ttvsurvey.config import RESULTS_DIR, ROOT
from ttvsurvey.ffi_search import product, run_group
from ttvsurvey.stitched_search import SEARCH_REVISION


def saved_group_counts(tic, pipeline, gaia, sectors, output):
    """Return cadence-group and flag counts for a complete, matching set of fits."""
    count = vetted = 0
    covered = []
    for path in (output / f"TIC{tic}" / pipeline).glob("*s/blind.json"):
        try:
            row = json.loads(path.read_text())
        except json.JSONDecodeError:
            return None
        if (row.get("quicklook_revision") != SEARCH_REVISION or row.get("gaia_dr3_id") != gaia
                or row.get("status") != "ok" or row.get("tic_id") != tic
                or row.get("pipeline", "").lower() != pipeline
                or path.parent.name != f"{row.get('cadence_s')}s"):
            return None
        if output.resolve().is_relative_to(ROOT / "benchmarks") and not (row.get("all_figures_requested") and row.get("figures")):
            return None
        if any(not (path.parent / name).is_file() for name in row.get("figures", [])):
            return None
        fit_sectors = row.get("sectors", [])
        if not fit_sectors or not set(fit_sectors).issubset(sectors):
            return None
        if row.get("products") != [product(tic, sec, pipeline)[0].name for sec in fit_sectors]:
            return None
        covered.extend(fit_sectors)
        count += 1
        vetted += bool(row.get("vetted"))
    if count and sorted(covered) == sectors:
        return count, vetted
    return None


def run(manifest, output, tics=None):
    catalog = pd.read_csv(manifest, dtype={"tic_id": str, "gaia_dr3_id": str})
    output.mkdir(parents=True, exist_ok=True)
    multiplicity = catalog.groupby("tic_id").gaia_dr3_id.nunique()
    conflicts = set(multiplicity[multiplicity.gt(1)].index)
    selected = catalog
    if tics:
        missing = set(tics) - set(catalog.tic_id)
        if missing:
            raise ValueError(f"TICs missing from the input catalog: {sorted(missing)}")
        selected = catalog[catalog.tic_id.isin(tics)]
    groups = selected.groupby(["tic_id", "pipeline"], sort=False)
    with closing(sqlite3.connect(output / "progress.sqlite")) as db:
        db.execute("""CREATE TABLE IF NOT EXISTS groups
            (tic TEXT, pipeline TEXT, gaia TEXT, sectors TEXT, status TEXT, error TEXT,
             cadence_groups INTEGER, vetted INTEGER, PRIMARY KEY(tic, pipeline))""")
        for (tic, pipeline), matches in groups:
            matches = matches.sort_values("sector")
            sectors = json.dumps(sorted(set(map(int, matches.sector))))
            gaia = matches.gaia_dr3_id.iloc[0]
            if tic in conflicts:
                db.execute("INSERT OR REPLACE INTO groups VALUES (?,?,?,?,?,?,?,?)",
                           (tic, pipeline, None, sectors, "ambiguous_identity",
                            "TIC has conflicting Gaia assignments in the manifest", 0, 0))
                db.commit()
                continue
            prior = db.execute("SELECT gaia, sectors, status FROM groups WHERE tic=? AND pipeline=?",
                               (tic, pipeline)).fetchone()
            if prior == (gaia, sectors, "ok") and saved_group_counts(tic, pipeline, gaia, json.loads(sectors), output):
                continue
            count = vetted = 0
            try:
                run_group(tic, pipeline, matches, manifest, prefetch=True)
                # Quicklook disables network access and limits memory inside this child.
                with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as pool:
                    rows = pool.submit(run_group, tic, pipeline, matches, manifest, False, output).result()
                covered = sorted(s for row in rows for s in row["sectors"])
                if json.dumps(covered) != sectors:
                    raise ValueError("Saved cadence groups do not cover the target sectors")
                count = len(rows)
                vetted = sum(bool(r.get("vetted")) for r in rows if r["status"] == "ok")
                errors = [r["error"] for r in rows if r["status"] != "ok"]
                status, error = ("failed", "; ".join(errors)) if errors else ("ok", "")
            except Exception as exc:
                status, error = "failed", f"{type(exc).__name__}: {exc}"
            db.execute("INSERT OR REPLACE INTO groups VALUES (?,?,?,?,?,?,?,?)",
                       (tic, pipeline, gaia, sectors, status, error, count, vetted))
            db.commit()
        results = pd.read_sql_query("SELECT * FROM groups", db)
    summarize(catalog, results, output, manifest)


def summarize(catalog, results, output, manifest=None):
    dispositions = pd.read_csv(ROOT / "data/published/tic_dispositions.csv", dtype=str)
    by_tic = dispositions.set_index("tic_id").flag.to_dict()
    alias_rows = pd.read_csv(ROOT / "data/published/exofop_gaia_aliases.csv", dtype=str)
    gaia_by_tic = alias_rows.set_index("tic_id").gaia_dr3_id.to_dict()
    parents = {(r.tic_id, r.parent_tic, int(r.sector)) for r in dispositions.itertuples()
               if r.flag == "DUPLICATE"}
    assignments = catalog.groupby("tic_id").gaia_dr3_id.nunique()
    ambiguous = assignments[assignments.gt(1)].index
    if len(ambiguous):
        excluded = (catalog.loc[catalog.tic_id.isin(ambiguous), ["tic_id", "pipeline"]]
                    .drop_duplicates().rename(columns={"tic_id": "tic"}))
        excluded = excluded.assign(status="ambiguous_identity", vetted=0, cadence_groups=0,
                                   error="TIC has conflicting Gaia assignments in the manifest")
        results = pd.concat([results.loc[~results.tic.isin(ambiguous)], excluded], ignore_index=True)
    flagged = set(zip(results.loc[results.vetted.gt(0), "tic"], results.loc[results.vetted.gt(0), "pipeline"]))
    eligibility = []
    keys = catalog[["tic_id", "pipeline"]].drop_duplicates()
    flagged_catalog = catalog.merge(pd.DataFrame(sorted(flagged), columns=["tic_id", "pipeline"]),
                                    on=["tic_id", "pipeline"], validate="many_to_one")
    for (tic, pipeline), matches in flagged_catalog.groupby(["tic_id", "pipeline"], sort=False):
        raw_count = eligible_count = 0
        reasons = set()
        paths = (output / f"TIC{tic}" / pipeline).glob("*s/blind.json")
        for path in paths:
            row = json.loads(path.read_text())
            if row.get("status") != "ok" or not row.get("vetted"):
                continue
            sectors = set(row["sectors"])
            if not sectors.issubset(set(matches.sector)):
                continue
            raw_count += 1
            reason = by_tic.get(tic, "")
            if not reason and "planned_tic" in matches:
                associations = matches[matches.sector.isin(sectors)]
                if any(str(r.planned_tic) != tic and (str(r.planned_tic), tic, r.sector) not in parents
                       and not (gaia_by_tic.get(tic) == r.gaia_dr3_id == gaia_by_tic.get(str(r.planned_tic)))
                       for r in associations.itertuples()):
                    reason = "unverified_positional_association"
            if reason:
                reasons.add(reason)
            else:
                eligible_count += 1
        eligibility.append((tic, pipeline, raw_count, eligible_count, ",".join(sorted(reasons))))
    identity = pd.DataFrame(eligibility, columns=["tic", "pipeline", "raw_flags_on_disk",
                                                  "eligible_vetted_groups", "identity_exclusions"])
    statuses = results.merge(catalog[["tic_id","pipeline"]].drop_duplicates(),
                             left_on=["tic","pipeline"], right_on=["tic_id","pipeline"], validate="one_to_one").drop(columns="tic_id")
    statuses = statuses.merge(identity, on=["tic", "pipeline"], how="left", validate="one_to_one")
    for col in ("raw_flags_on_disk", "eligible_vetted_groups"):
        statuses[col] = pd.to_numeric(statuses[col]).fillna(0).astype(int)
    statuses.loc[statuses.status.ne("ok"), "eligible_vetted_groups"] = 0
    results = catalog[["tic_id", "pipeline", "gaia_dr3_id"]].drop_duplicates().merge(
        statuses, left_on=["tic_id", "pipeline"], right_on=["tic", "pipeline"],
        how="left", validate="many_to_one")
    results["status"] = results.status.fillna("pending")
    results.to_csv(output / "host_pipeline_results.csv", index=False)
    complete = results.status.eq("ok").groupby(results.gaia_dr3_id).all()
    ambiguous = results.status.eq("ambiguous_identity").groupby(results.gaia_dr3_id)
    fully_excluded = ambiguous.all()
    summary = dict(hosts_with_only_ambiguous_groups=int(fully_excluded.sum()),
                   hosts_with_some_ambiguous_groups=int((ambiguous.any() & ~fully_excluded).sum()),
                   planned_unique_hosts=len(complete), all_pipelines_successful=int(complete.sum()),
                   planned_pipeline_groups=len(keys), groups_pending=len(keys) - len(statuses), groups_successful=int(statuses.status.eq("ok").sum()),
                   groups_failed=int(statuses.status.eq("failed").sum()),
                   ambiguous_pipeline_groups=int(statuses.status.eq("ambiguous_identity").sum()),
                   quicklook_vetted_groups=int(statuses.vetted.sum()),
                   vetted_groups=int(statuses.eligible_vetted_groups.sum()))
    if {"role","planet"}.issubset(catalog.columns) and summary["groups_successful"] == len(keys):
        from ttvsurvey.ffi_control_match import summarize_blind
        summarize_blind(output)
    if manifest is not None:
        checkpoint = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        status = "Partial" if summary["groups_pending"] else "Finished"
        relative = os.path.relpath(manifest, output)
        lines = ["# Full-frame blind transit search", "",
                 f"{status} as of {checkpoint}. The [input catalog]({relative}) contains "
                 f"{len(complete):,} distinct Gaia sources and {len(keys):,} TIC–pipeline groups. "
                 f"Quicklook completed all listed pipelines for {int(complete.sum()):,}/{len(complete):,} sources.", "",
                 "| Successful groups | Failed | Ambiguous identity | Pending |", "| ---: | ---: | ---: | ---: |",
                 f"| {summary['groups_successful']:,} | {summary['groups_failed']:,} | "
                 f"{summary['ambiguous_pipeline_groups']:,} | {summary['groups_pending']:,} |", "",
                 f"For {summary['hosts_with_only_ambiguous_groups']:,} Gaia sources, every listed group has an ambiguous identity. "
                 f"Another {summary['hosts_with_some_ambiguous_groups']:,} sources have both an excluded group "
                 "and at least one group with an unambiguous catalog identity.", "",
                 f"The batch checkpoint records {summary['quicklook_vetted_groups']} flagged cadence groups. "
                 f"{summary['vetted_groups']} passed the source-identity checks in successful TIC–pipeline groups.", "",
                 f"Quicklook revision `{SEARCH_REVISION}`. Each pipeline is searched separately at each measured cadence. "
                 "Target fits and figures are stored in `TIC<id>/<pipeline>/<cadence>s/`. "
                 "[Host outcomes and errors](host_pipeline_results.csv) · [Machine-readable summary](summary.json)", ""]
        if (output / "cadence_results.md").is_file():
            lines.extend(["[Benchmark and control periods, transit counts and figures](cadence_results.md)", ""])
        inventory = Path(manifest).with_name("ffi_summary.json")
        if Path(manifest).name == "ffi_host_sectors.csv" and inventory.is_file():
            stats = json.loads(inventory.read_text())
            if "recovery_tic_overlap" in stats:
                lines.extend([f"Of {stats['unique_tics']:,} distinct catalog TICs, "
                              f"{stats['recovery_tic_overlap']} appear in the benchmark list and "
                              f"{stats['control_only_tic_overlap']} additional TICs appear in the control lists. "
                              f"{stats['tics_with_conflicting_gaia']} TICs have conflicting Gaia assignments "
                              "and are excluded from the blind fits. "
                              f"[Input catalog counts]({os.path.relpath(inventory, output)})", ""])
        (output / "README.md").write_text("\n".join(lines))
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=RESULTS_DIR / "discovery_coverage/ffi_host_sectors.csv")
    parser.add_argument("--output", type=Path, default=RESULTS_DIR / "ffi_search")
    parser.add_argument("--tic", action="append", help="Process this catalog TIC while retaining full-catalog totals (repeatable)")
    parser.add_argument("--summary-only", action="store_true", help="Refresh counts from existing fits and the progress database")
    args = parser.parse_args(argv)
    if args.summary_only:
        catalog = pd.read_csv(args.manifest, dtype={"tic_id": str, "gaia_dr3_id": str, "planned_tic": str})
        uri = (args.output / "progress.sqlite").resolve().as_uri() + "?mode=ro"
        if (args.output / "progress.sqlite").is_file():
            with closing(sqlite3.connect(uri, uri=True)) as db:
                results = pd.read_sql_query("SELECT * FROM groups", db)
        else:
            results = pd.DataFrame(columns=["tic", "pipeline", "gaia", "sectors", "status", "error",
                                            "cadence_groups", "vetted"])
        # Verify successful groups against the current manifest and saved products.
        results = results.loc[results.status.ne("ok")]
        recorded = set(zip(results.tic, results.pipeline))
        saved = {(p.parents[2].name[3:], p.parents[1].name)
                 for p in args.output.glob("TIC*/*/*s/blind.json")} - recorded
        if saved:
            candidates = catalog.merge(pd.DataFrame(sorted(saved), columns=["tic_id", "pipeline"]),
                                       on=["tic_id", "pipeline"], validate="many_to_one")
            recovered = []
            for (tic, pipeline), matches in candidates.groupby(["tic_id", "pipeline"]):
                sectors = sorted(set(map(int, matches.sector)))
                gaia = matches.gaia_dr3_id.iloc[0]
                counts = saved_group_counts(tic, pipeline, gaia, sectors, args.output)
                if counts:
                    recovered.append(dict(tic=tic, pipeline=pipeline, gaia=gaia, sectors=json.dumps(sectors),
                                          status="ok", error="", cadence_groups=counts[0], vetted=counts[1]))
            results = pd.concat([results, pd.DataFrame(recovered)], ignore_index=True)
        args.output.mkdir(parents=True, exist_ok=True)
        summarize(catalog, results, args.output, args.manifest)
    else:
        run(args.manifest, args.output, args.tic)


if __name__ == "__main__":
    main()
