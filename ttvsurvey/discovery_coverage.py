"""Audit the original under-100-Myr, 2-minute blind search population by unique TIC."""
import json
from datetime import datetime, timezone

import pandas as pd

from ttvsurvey import pilot
from ttvsurvey.config import RESULTS_DIR, ROOT, SETTINGS


def audit(eligible, pilot_runs, sector_runs):
    measured = sector_runs.dropna(subset=["period"]).groupby("tic_id").sector.agg(set)
    completed = set(pilot_runs.loc[pilot_runs.status.eq("ok"), "tic_id"])
    out = eligible.copy()
    out["pilot_completed"] = out.tic_id.isin(completed)
    out["measured_sectors"] = [
        ",".join(map(str, sorted(measured.get(tic, set()) & set(map(int, sectors.split(","))))))
        for tic, sectors in zip(out.tic_id, out.sectors)
    ]
    out["all_listed_sectors_measured_individually"] = out.measured_sectors.eq(out.sectors)
    out["has_measured_sector"] = out.measured_sectors.ne("")
    out["never_searched_successfully"] = ~(out.pilot_completed | out.has_measured_sector)
    return out


def pilot_replay_epochs(tic, pilot_t0, pilot_period, replay):
    """Compare unique timings by cycle of the original pilot ephemeris."""
    import h5py

    paths = list((ROOT / "runs" / "pilot" / "stars" / f"TIC{tic}").glob("*_tls.h5"))
    if len(paths) != 1:
        return None
    with h5py.File(paths[0]) as archive:
        pilot_times = pd.DataFrame({"pilot_btjd": archive["ttv_tcs"][:],
                                    "pilot_err_days": archive["ttv_tc_errs"][:]})
    replay_times = pd.DataFrame(replay["timed_epochs"], columns=["tc_btjd", "tc_err_days"])
    for frame, col in ((pilot_times, "pilot_btjd"), (replay_times, "tc_btjd")):
        frame["epoch"] = ((frame[col] - pilot_t0) / pilot_period).round().astype(int)
    joined = pilot_times.merge(replay_times, on="epoch", how="outer", validate="one_to_one")
    joined["tic_id"] = tic
    joined["delta_sec"] = (joined.tc_btjd - joined.pilot_btjd) * 86400
    return joined.sort_values("epoch")


def stitched_coverage():
    """Audit saved blind results against every listed sector, by unique host."""
    folder = RESULTS_DIR / "discovery_coverage"
    hosts = pd.read_csv(folder / "hosts_under_1gyr.csv", dtype={"tic_id":str, "gaia_dr3_id":str})
    products = pd.read_csv(folder / "spoc_products.csv", dtype={"tic_id":str})
    from ttvsurvey.spoc_prefetch import published_availability
    availability = published_availability(products)
    unpublished = products[availability.eq("absent_from_sector_manifest")].groupby("tic_id").sector.agg(set)
    available = products.dropna(subset=["product"]).groupby("tic_id").sector.agg(set)
    parent_rows = {}
    for filename, association in (("spoc_parent_products.csv", "archive_parent"),
                                  ("spoc_gaia_alias_products.csv", "same_gaia_dr3")):
        parent_path = folder / filename
        if not parent_path.exists():
            continue
        for row in pd.read_csv(parent_path, dtype=str).itertuples():
            path = RESULTS_DIR / "stitched_search" / f"TIC{row.tic_id}" / "blind.json"
            parent_result = json.loads(path.read_text()) if path.exists() else {}
            covered = (parent_result.get("status") == "ok" and parent_result.get("tic_id") == row.tic_id
                       and int(row.sector) in parent_result["sectors"] and row.product in parent_result["products"])
            parent_rows.setdefault((row.planned_tic, row.gaia_dr3_id), []).append((row.tic_id, int(row.sector), covered, association))
    pilot_existing = folder / "pilot_existing_fits.csv"
    existing_sectors = {}
    if pilot_existing.exists():
        fits = pd.read_csv(pilot_existing, dtype={"tic_id": str})
        existing_sectors = fits.groupby("tic_id").sector.agg(set)
    supplemental = {}
    for path in folder.glob("TIC*_s*/result.json"):
        row = json.loads(path.read_text())
        if row["status"] == "ok":
            tic = str(row["tic_id"])
            for sector in row["sectors"]:
                if path.parent.name != f"TIC{tic}_s{sector:03d}":
                    raise ValueError(f"Unexpected single-sector result identity in {path}")
                supplemental.setdefault(tic, set()).add(sector)
    from ttvsurvey.stitched_search import SEARCH_REVISION
    by_sector = products.dropna(subset=["product"]).set_index(["tic_id", "sector"])["product"].to_dict()
    rows = []
    for host in hosts.itertuples():
        sectors = set(map(int, str(host.sectors).split(",")))
        cached = available.get(host.tic_id, set()) & sectors
        absent = unpublished.get(host.tic_id, set()) & sectors
        obtainable = sectors - absent
        path = RESULTS_DIR / "stitched_search" / f"TIC{host.tic_id}" / "blind.json"
        result = json.loads(path.read_text()) if path.exists() else {}
        searched = set(result.get("sectors", []))
        saved_success = result.get("status") == "ok"
        current_fit = (result.get("quicklook_revision") == SEARCH_REVISION
                       and result.get("raw_detected") is not None
                       and result.get("products") == [by_sector.get((host.tic_id, sec)) for sec in result.get("sectors", [])])
        success = saved_success and current_fit
        if result and result.get("tic_id") != host.tic_id:
            raise ValueError(f"Mismatched result identity in {path}")
        full = success and searched == sectors
        parents = parent_rows.get((host.tic_id, host.gaia_dr3_id), [])
        parent_sectors = {sector for _, sector, covered, kind in parents if covered and kind == "archive_parent"} & sectors
        alias_sectors = {sector for _, sector, covered, kind in parents if covered and kind == "same_gaia_dr3"} & sectors
        rows.append(dict(tic_id=host.tic_id, gaia_dr3_id=host.gaia_dr3_id,
                         age_bin="under_100_myr" if host.age_myr < SETTINGS.young_age_myr else "100_to_under_1000_myr",
                         listed=len(sectors), cached=len(cached), all_products_cached=cached == sectors,
                         unpublished_sectors=",".join(map(str, sorted(absent))),
                         no_published_product=not obtainable,
                         all_available_products_cached=bool(obtainable) and cached == obtainable,
                         all_available_sectors_searched=success and searched == obtainable,
                         stitched_status=("pending" if saved_success and not current_fit else
                                          result.get("status", "no_published_product" if not obtainable else "pending")),
                         prior_fit_requires_replay=saved_success and not current_fit,
                         all_sectors_searched=full,
                         partial_success=success and not full, failed=result.get("status")=="failed",
                         failure_type=result.get("error_type"), failure_reason=result.get("error"),
                         result_path=f"../stitched_search/TIC{host.tic_id}/blind.json" if result else "",
                         found_period_days=result.get("found_period"), sde=result.get("sde"),
                         measured_epochs=result.get("n_timed"), raw_detected=result.get("raw_detected"),
                         vetted=result.get("vetted"),
                         verified_parent_tic=",".join(sorted({tic for tic, _, _, kind in parents if kind == "archive_parent"})),
                         n_parent_sectors_searched=len(parent_sectors),
                         same_gaia_alias_tic=",".join(sorted({tic for tic, _, _, kind in parents if kind == "same_gaia_dr3"})),
                         n_same_gaia_alias_sectors_searched=len(alias_sectors),
                         all_sectors_including_aliases=(parent_sectors | alias_sectors | (searched if success else set())) == sectors,
                         all_sectors_including_parents=(parent_sectors | (searched if success else set())) == sectors,
                         supplemental_sectors=",".join(map(str, sorted(supplemental.get(host.tic_id, set()) & sectors))),
                         verified_existing_pilot_fit=bool(existing_sectors.get(host.tic_id, set()) & sectors),
                         any_search_success=(not host.never_searched_successfully or saved_success
                                             or bool(parent_sectors | alias_sectors)
                                             or bool(supplemental.get(host.tic_id, set()) & sectors)
                                             or bool(existing_sectors.get(host.tic_id, set()) & sectors))))
    table = pd.DataFrame(rows)
    table.to_csv(folder / "stitched_hosts.csv", index=False)
    counts = table.groupby("age_bin").agg(eligible_tics=("tic_id","nunique"),
        unique_gaia=("gaia_dr3_id","nunique"), all_products_cached=("all_products_cached","sum"),
        no_published_product=("no_published_product","sum"),
        all_available_products_cached=("all_available_products_cached","sum"),
        all_available_sectors_searched=("all_available_sectors_searched","sum"),
        all_sectors_searched=("all_sectors_searched","sum"), partial_success=("partial_success","sum"),
        all_sectors_including_parents=("all_sectors_including_parents","sum"),
        all_sectors_including_aliases=("all_sectors_including_aliases","sum"),
        failed=("failed","sum"), any_search_success=("any_search_success","sum"))
    counts.to_csv(folder / "stitched_coverage_by_age.csv")
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    summary = ["# Under-1-Gyr discovery search coverage", "",
               f"As of {stamp}, {len(table):,} TICs account for {len(products):,} listed host–sector pairs. "
               f"The manifest records {products['product'].notna().sum():,} cached two-minute SPOC products, "
               f"{availability.eq('absent_from_sector_manifest').sum()} pairs absent from the official sector "
               f"lists and {availability.eq('pending').sum()} unresolved pairs.", "",
               "| Age | Eligible hosts | All obtainable sectors cached | All obtainable sectors searched | "
               "Failed | No published product under this TIC |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for age, row in counts.iterrows():
        summary.append(f"| {age.replace('_', ' ')} | {row.eligible_tics:,} | {row.all_available_products_cached:,} "
                       f"| {row.all_available_sectors_searched:,} | {row.failed:,} | {row.no_published_product:,} |")
    summary.extend(["", "The search columns count native stitched searches on the requested TIC. "
                    "The per-host table also records historical pilot and single-sector coverage, "
                    "verified archive parents and same-Gaia aliases.", "",
                    "[Host catalog](hosts_under_1gyr.csv) · [SPOC products](spoc_products.csv) · "
                    "[Per-host coverage](stitched_hosts.csv) · [Coverage by age](stitched_coverage_by_age.csv) "
                    "· [Full-frame inventory](ffi_summary.json)", "",
                    "Refresh with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.discovery_coverage --stitched`.", ""])
    storage = folder / "ffi_cache_size_estimate.csv"
    if storage.is_file():
        sizes = pd.read_csv(storage)
        summary.extend([f"The estimated FITS input footprint for {sizes.planned_products.sum():,} "
                        f"full-frame products is {sizes.estimated_fits_bytes.sum()/1e9:.1f} GB. "
                        f"The estimate uses median file sizes from {sizes.sample_files.sum()} cached "
                        "products grouped by pipeline and sector range. It covers the full input collection "
                        "and excludes generated results. [Size estimates by group](ffi_cache_size_estimate.csv) "
                        "· [Full-frame run status](../ffi_search/README.md)", ""])
    statuses = table.stitched_status.value_counts()
    summary.extend([f"Direct stitched searches have {statuses.get('ok', 0):,} successful hosts, "
                    f"{statuses.get('failed', 0):,} failed hosts and {statuses.get('pending', 0):,} pending "
                    f"hosts. {statuses.get('no_published_product', 0):,} hosts have no published product "
                    "under their catalog TIC. The per-host table links the saved result and records "
                    "the error message for each failure.", ""])
    if pilot_existing.exists():
        summary.extend(["The [existing pilot fit audit](pilot_existing_fits.csv) records four target-matched "
                        "SPOC products from runs that encountered an existing output. All four saved "
                        "the TTV search flag and none reported a timing detection. The original pilot "
                        "completion count remains 184/200.", ""])
    if (folder / "pilot_nonpositive_by_sector.csv").exists():
        summary.extend(["The [pilot flux audit](pilot_nonpositive_by_sector.csv) reproduces all eleven "
                        "logged non-positive corrected-flux fractions from the original 13 sector products. "
                        "Each host exceeded the 1% limit after pooling its sectors. The aperture-flux "
                        "fraction stayed below 1% in every sector.", ""])
    retry = RESULTS_DIR / "stitched_search/TIC253181080/blind.json"
    if retry.exists():
        result = json.loads(retry.read_text())
        if result.get("status") == "ok":
            summary.extend([f"TIC 253181080 originally failed its TIC lookup. The [offline rerun]"
                            f"(../stitched_search/TIC253181080/blind.json) used sectors "
                            f"{', '.join(map(str, result['sectors']))}, found a {result['found_period']:.3f}-day "
                            f"peak (SDE {result['sde']:.2f}), and timed {result['n_timed']} transits.", ""])
    for tic, sectors in sorted(supplemental.items()):
        for sector in sorted(sectors):
            name = f"TIC{tic}_s{sector:03d}"
            row = json.loads((folder / name / "result.json").read_text())
            summary.extend([f"The [sector {sector} replay for TIC {tic}]({name}/result.json) "
                            f"timed {row['n_timed']} transits at {row['timing_period']:.5f} days."
                            if row.get("timing_period") else f"The [sector {sector} replay for TIC {tic}]"
                            f"({name}/result.json) produced no timing period.", ""])
            if (folder / name / "README.md").is_file():
                summary.extend([f"[Sector {sector} timing comparison for TIC {tic}]({name}/README.md)", ""])
    if (folder / "pilot_flag_sector_omissions.csv").exists():
        summary.extend(["The three archived pilot TTV flags were replayed against a linear "
                        "ephemeris with each contributing sector omitted. TIC 319935128 passed "
                        "the timing cut in all five omissions, TIC 91949065 in all six. TIC "
                        "12743469 had only three timings across two sectors and neither omission "
                        "left enough timings to test. [Sector-omission results]"
                        "(pilot_flag_sector_omissions.csv)", ""])
        flagged = pd.read_csv(RESULTS_DIR / "pilot_results.csv", dtype={"tic_id": str})
        summary.extend(["| Pilot-flagged TIC | Pilot period (days) | Stitched period (days) | "
                        "Timed transits | Stitched vetted flag |", "| --- | ---: | ---: | ---: | --- |"])
        epoch_tables = []
        for r in flagged.loc[flagged.ttv_detected.eq(True)].itertuples():
            relative = f"../stitched_search/TIC{r.tic_id}/blind.json"
            file = folder / relative
            current = json.loads(file.read_text()) if file.exists() else {}
            if current.get("status") == "ok":
                compared = pilot_replay_epochs(r.tic_id, r.t0, r.found_period, current)
                if compared is not None:
                    epoch_tables.append(compared)
                summary.append(f"| [{r.tic_id}]({relative}) | {r.found_period:.5f} | "
                               f"{current['found_period']:.5f} | {current['n_timed']} | {current['vetted']} |")
            else:
                summary.append(f"| {r.tic_id} | {r.found_period:.5f} | "
                               f"{current.get('status', 'pending')} | — | — |")
        summary.append("")
        epoch_path = folder / "pilot_native_replay_epochs.csv"
        if epoch_tables:
            epochs = pd.concat(epoch_tables, ignore_index=True)
            epochs.to_csv(epoch_path, index=False)
            paired = epochs.delta_sec.dropna()
            if len(paired):
                summary.extend([f"Across {epochs.tic_id.nunique()} completed replays with a pilot archive, "
                                f"{len(paired)} of {len(epochs)} distinct host–epoch pairs have timings in both runs. "
                                f"The largest absolute midtime difference is {paired.abs().max():.4g} seconds. "
                                "[Per-epoch replay comparison](pilot_native_replay_epochs.csv)", ""])
        else:
            epoch_path.unlink(missing_ok=True)
    if (folder / "pilot_alternate_timing_summary.csv").exists():
        summary.extend(["The [alternate-reduction timing comparison](pilot_alternate_timing_summary.csv) "
                        "uses cached QLP and TESS-SPOC photometry from the historical pilot sectors. "
                        "Fits used the pilot TLS period, reference midtime and duration, masked detrending, "
                        "and the survey planet-level timing test. Only TIC 319935128 in QLP passed "
                        "(1/6 host–reduction pairs). Its ten shared midtimes differed from the pilot "
                        "by a median absolute 64.7 minutes. The TESS-SPOC reduction for that host "
                        "covered three of five pilot sectors and matched five midtimes within a median "
                        "absolute 1.93 minutes. Shared-epoch O−C values use a separate weighted linear "
                        "ephemeris per reduction, fitted on those same epochs. All reductions use TESS "
                        "observations. [Epoch measurements](pilot_alternate_timing_epochs.csv)", ""])
    if (folder / "pilot_same_method_summary.csv").exists():
        summary.extend(["With the same masked biweight detrending and timing fit, QLP and SPOC for "
                        "TIC 319935128 still differed by a median absolute 41.9 minutes on nine epochs "
                        "also timed by the pilot. [Common-method results for all three pilot flags]"
                        "(pilot_same_method_summary.csv) · [Per-epoch comparison](pilot_same_method_epochs.csv)", ""])
    if (folder / "TIC319935128_pipeline_comparison/matched_cadence_epochs.csv").exists():
        summary.extend(["A separate check averaged the 120-second SPOC samples over QLP's 200- or "
                        "600-second exposure windows, weighting by time overlap and retaining windows with "
                        "at least 95% SPOC coverage. Both fits used those same timestamps, yielded ten timings "
                        "each, and passed the planet-level timing test. The nine shared timings differed by "
                        "a median absolute 34.7 minutes. [Matched-cadence epochs]"
                        "(TIC319935128_pipeline_comparison/matched_cadence_epochs.csv) · [Coverage by sector]"
                        "(TIC319935128_pipeline_comparison/coverage.csv)", ""])
    (folder / "README.md").write_text("\n".join(summary))
    direct_search_report(table, folder, stamp, SEARCH_REVISION)
    print(counts.to_string())


def direct_search_report(table, catalog_dir, stamp, revision):
    run_dir = RESULTS_DIR / "stitched_search"
    run_dir.mkdir(exist_ok=True)
    counts = table.stitched_status.value_counts().to_dict()
    completed = counts.get("ok", 0)
    vetted = int((table.stitched_status.eq("ok") & table.vetted.eq(True)).sum())
    summary = dict(planned_hosts=len(table), successful=completed, failed=counts.get("failed", 0),
                   pending=counts.get("pending", 0), no_published_product=counts.get("no_published_product", 0),
                   prior_fits_requiring_replay=int(table.prior_fit_requires_replay.sum()), vetted_hosts=vetted)
    if sum(summary[k] for k in ("successful", "failed", "pending", "no_published_product")) != len(table):
        raise ValueError("Direct search statuses do not partition the discovery catalog")
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = ["# Blind discovery search on two-minute SPOC light curves", "",
             f"As of {stamp}, {completed:,}/{len(table):,} catalog hosts have successful direct fits "
             f"from native Quicklook revision `{revision}`. {summary['failed']:,} failed, "
             f"{summary['pending']:,} are pending and {summary['no_published_product']:,} have no "
             "published product under the catalog TIC.", "",
             f"Quicklook returned a vetted TTV flag for {vetted}/{completed} completed hosts. "
             "These automated flags require inspection of the light curves.", "",
             "The search runs `ql run --ttv-search` on the cached SPOC sectors for each TIC. "
             "[Input catalog](../discovery_coverage/hosts_under_1gyr.csv) · "
             "[Sector products](../discovery_coverage/spoc_products.csv) · "
             "[Host outcomes and errors](../discovery_coverage/stitched_hosts.csv) · [Counts](summary.json)", ""]
    flags = table[table.stitched_status.eq("ok") & table.vetted.eq(True)]
    if not flags.empty:
        lines.extend(["### Automated flags on direct catalog hosts", "",
                      "| TIC | Timed epochs | Review figures |", "| --- | ---: | --- |"])
        figure_names = {"blind_river.png": "River plot", "blind_ttv.png": "Timing residuals",
                        "blind_ttv_transits.png": "Individual transits"}
        for row in flags.sort_values("tic_id").itertuples():
            host = f"TIC{row.tic_id}"
            saved = json.loads((run_dir / host / "blind.json").read_text())
            links = [f"[{figure_names.get(name, name)}]({host}/{name})"
                     for name in saved.get("figures", []) if (run_dir / host / name).is_file()]
            lines.append(f"| {row.tic_id} | {int(row.measured_epochs)} | {' · '.join(links)} |")
        lines.append("")
    if (catalog_dir / "pilot_flag_epochs_by_sector.csv").is_file():
        lines.extend(["The pilot inspection attributed the signals on TICs 12743469, 319935128 and "
                      "91949065 to stellar variability. That interpretation awaits independent inspection. "
                      "The timing statistic on TIC 319935128 passed after each of five sector omissions, "
                      "and TIC 91949065 passed after all six. For TIC 12743469, either omission left "
                      "fewer than three timings. These tests assess timing repeatability. "
                      "[Pilot inspection](../../README.md#pilot-search-of-other-young-members) · "
                      "[Epochs and sectors](../discovery_coverage/pilot_flag_epochs_by_sector.csv) · "
                      "[Omission tests](../discovery_coverage/pilot_flag_sector_omissions.csv)", ""])
    parent_check = run_dir / "TIC301300706/README.md"
    if parent_check.is_file():
        lines.extend(["Sector 39 also produced an automated flag in the archive parent aperture "
                      "for planned TIC 1310815606. Its host association remains unresolved. "
                      "[Parent aperture and blend checks](TIC301300706/README.md)", ""])
    sample_path = catalog_dir / "older_single_sector_sample.csv"
    if sample_path.exists():
        sample = pd.read_csv(sample_path, dtype={"tic_id": str, "gaia_dr3_id": str})
        columns = ["tic_id", "gaia_dr3_id", "stitched_status", "found_period_days", "sde", "measured_epochs",
                   "raw_detected", "vetted", "failure_reason", "result_path"]
        sample = sample.merge(table[columns], on=["tic_id", "gaia_dr3_id"], how="left", validate="one_to_one")
        n_done = int(sample.stitched_status.eq("ok").sum())
        n_flags = int((sample.stitched_status.eq("ok") & sample.vetted.eq(True)).sum())
        sample.to_csv(run_dir / "older_single_sector_results.csv", index=False)
        lines.extend(["### Single-sector sample aged 100 to under 1,000 Myr", "",
                      f"A seeded sample (NumPy PCG64, seed {int(sample.seed.iloc[0])}) drew {len(sample)} TICs "
                      f"without replacement from {int(sample.selection_pool.iloc[0]):,} previously unsearched "
                      "nonbenchmark hosts with one listed sector and a cached product, sorted by TIC as text. "
                      f"{n_done}/{len(sample)} completed, {sample.stitched_status.eq('failed').sum()} failed "
                      f"and {sample.stitched_status.eq('pending').sum()} are pending. "
                      f"{n_flags} completed hosts received a vetted flag. "
                      "[Eligible pool](../discovery_coverage/older_single_sector_pool.csv) · "
                      "[Selection](../discovery_coverage/older_single_sector_sample.csv) · "
                      "[Per-host results](older_single_sector_results.csv)", ""])
    diagnostics = sorted(run_dir.glob("TIC*/sap_diagnostic/result.json"))
    if diagnostics:
        lines.extend(["### Aperture-flux follow-up", "",
                      "The primary counts above use PDCSAP. These separate searches use SAP from "
                      "the same SPOC product after the corrected flux failed the positivity check.", ""])
        audit_file = run_dir / "positivity_failures_by_sector.csv"
        if audit_file.is_file():
            audit = pd.read_csv(audit_file, dtype={"tic_id": str})
            passes = audit.sap_flux_finite.gt(0) & audit.sap_flux_nonpositive.le(0.01 * audit.sap_flux_finite)
            lines.extend([f"Across {audit.tic_id.nunique()} failed hosts, {passes.sum()}/{len(audit)} "
                          "audited sector products meet the 1% nonpositive-flux limit in SAP. "
                          f"The estimated target fraction of the aperture ranges from "
                          f"{100 * audit.crowding.min():.1f}% to {100 * audit.crowding.max():.1f}%. "
                          "[Flux counts and crowding by sector](positivity_failures_by_sector.csv)", "",
                          "Reproduce the flux counts with "
                          "`scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.discovery_flux_audit`. "
                          "To replay one fit, use `PYTHONPATH=runs/post112/quicklook:. MPLBACKEND=Agg "
                          "scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.discovery_flux_audit "
                          "--fit-sap TIC_NUMBER`.", ""])
        records = [(path, json.loads(path.read_text())) for path in diagnostics]
        completed = [record for _, record in records if record.get("status") == "ok"]
        if completed:
            timed = sum(record["n_timed"] > 0 for record in completed)
            flagged = sum(bool(record["vetted"]) for record in completed)
            lines.extend([f"Of {len(completed)} completed SAP searches, {timed} timed at least one transit "
                          f"and {flagged} returned a vetted flag.", ""])
        for path, record in records:
            host = path.parent.parent.name
            lines.append(f"- {host} · [Primary outcome]({host}/blind.json) · "
                         f"[SAP diagnostic]({path.relative_to(run_dir)}) · " +
                         (f"{record['n_timed']} timed epochs, vetted flag " +
                          ("yes" if record["vetted"] else "no") if "vetted" in record else "fit unavailable"))
        lines.append("")
    (run_dir / "README.md").write_text("\n".join(lines))


def main():
    sectors = [int(p.stem[1:]) for p in sorted(pilot.LISTS.glob("S*.csv"))]
    targets = pilot.spoc_targets(sectors)
    members = pd.read_parquet(ROOT / "cache" / "members_selected.parquet")
    def read(name):
        return pd.read_csv(RESULTS_DIR / name, dtype={"tic_id": str})
    searched = pilot._searched_by_gallery()
    known = set(read("inventory_young.csv").tic_id)
    eligible = pilot.select(targets, members, searched, known)
    runs = pd.concat([read("sector_gp/runs.csv"), read("sector_gp_ext/runs.csv")])
    coverage = audit(eligible, read("pilot_results.csv"), runs)
    folder = RESULTS_DIR / "discovery_coverage"
    folder.mkdir(exist_ok=True)
    coverage.to_csv(folder / "hosts.csv", index=False)
    summary = {"eligible_unique_hosts": len(coverage), "cached_sector_lists": len(sectors),
               "pilot_completed": int(coverage.pilot_completed.sum()),
               "any_measured_single_sector": int(coverage.has_measured_sector.sum()),
               "never_searched_successfully": int(coverage.never_searched_successfully.sum()),
               "without_completed_pilot_stitched_search": int((~coverage.pilot_completed).sum())}
    (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary, flush=True)

    # Match against the full sample together so competing Gaia counterparts
    # are resolved consistently across the age boundary.
    full = pilot.select(targets, members, searched, known, age_max_myr=SETTINGS.age_max_myr)
    coverage = audit(full, read("pilot_results.csv"), runs)
    coverage.to_csv(folder / "hosts_under_1gyr.csv", index=False)
    coverage["age_bin"] = coverage.age_myr.lt(SETTINGS.young_age_myr).map(
        {True: "under_100_myr", False: "100_to_under_1000_myr"}
    )
    counts = coverage.groupby("age_bin").agg(
        eligible_unique_hosts=("gaia_dr3_id", "nunique"),
        pilot_completed=("pilot_completed", "sum"),
        any_measured_sector=("has_measured_sector", "sum"),
        all_listed_sectors_measured_individually=("all_listed_sectors_measured_individually", "sum"),
        never_searched_successfully=("never_searched_successfully", "sum"),
    )
    counts.to_csv(folder / "coverage_by_age.csv")
    print(counts.to_string())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stitched", action="store_true")
    if parser.parse_args().stitched:
        stitched_coverage()
    else:
        main()
