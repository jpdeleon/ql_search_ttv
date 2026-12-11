"""Archive identity gates on raw cadence-group flags."""
import json

import pandas as pd

from ttvsurvey.ffi_batch import summarize


def test_flags_are_attributed_only_to_verified_sources(tmp_path):
    cases = [("301300709", "1310815606", 39, "ARTIFACT", 0),
             ("301300706", "1310815606", 39, "", 1),
             ("69883377", "1247277024", 12, "unverified_positional_association", 0),
             ("360020620", "1981303680", 14, "", 1)]
    manifest = []
    statuses = []
    for tic, planned, sector, _, _ in cases:
        manifest.append(dict(tic_id=tic, planned_tic=planned, gaia_dr3_id="2251529338122601728" if tic == "360020620" else planned, sector=sector, pipeline="qlp"))
        statuses.append(dict(tic=tic, pipeline="qlp", status="ok", vetted=1))
        path = tmp_path / f"TIC{tic}" / "qlp/600s/blind.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps(dict(status="ok", vetted=True, sectors=[sector])))
    summarize(pd.DataFrame(manifest), pd.DataFrame(statuses), tmp_path)
    table = pd.read_csv(tmp_path / "host_pipeline_results.csv", dtype={"tic": str}, keep_default_na=False).set_index("tic")
    for tic, _, _, reason, count in cases:
        assert table.loc[tic, "eligible_vetted_groups"] == count
        assert table.loc[tic, "identity_exclusions"] == reason
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["quicklook_vetted_groups"] == 4
    assert summary["vetted_groups"] == 2


def test_conflicting_tic_is_excluded_before_batch_reaches_it(tmp_path):
    catalog = pd.DataFrame([
        dict(tic_id="42", gaia_dr3_id="100", sector=1, pipeline="qlp"),
        dict(tic_id="42", gaia_dr3_id="101", sector=2, pipeline="tess-spoc"),
        dict(tic_id="43", gaia_dr3_id="100", sector=1, pipeline="qlp"),
    ])
    statuses = pd.DataFrame([dict(tic="42", pipeline="qlp", status="ok", vetted=1)])
    summarize(catalog, statuses, tmp_path)
    report = json.loads((tmp_path / "summary.json").read_text())
    assert report["planned_pipeline_groups"] == 3
    assert report["ambiguous_pipeline_groups"] == 2
    assert report["hosts_with_only_ambiguous_groups"] == 1
    assert report["hosts_with_some_ambiguous_groups"] == 1
    assert report["groups_pending"] == 1
    assert report["groups_successful"] == report["quicklook_vetted_groups"] == 0


def test_summary_without_database_counts_only_complete_matching_fits(tmp_path):
    from ttvsurvey.ffi_batch import SEARCH_REVISION, main, product

    manifest = tmp_path / "manifest.csv"
    rows = []
    for tic in ("42", "43", "44"):
        for sector in (1, 2):
            rows.append(dict(tic_id=tic, gaia_dr3_id="100", sector=sector, pipeline="qlp"))
        sectors = [1] if tic == "43" else [1, 2]
        path = tmp_path / f"TIC{tic}/qlp/1800s/blind.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps(dict(
            tic_id=tic, gaia_dr3_id="101" if tic == "44" else "100",
            pipeline="qlp", cadence_s=1800, sectors=sectors, status="ok",
            products=[product(tic, sector, "qlp")[0].name for sector in sectors],
            quicklook_revision=SEARCH_REVISION, vetted=False,
        )))
    pd.DataFrame(rows).to_csv(manifest, index=False)
    main(["--summary-only", "--manifest", str(manifest), "--output", str(tmp_path)])
    table = pd.read_csv(tmp_path / "host_pipeline_results.csv", dtype={"tic_id": str})
    assert table.set_index("tic_id").status.to_dict() == {"42": "ok", "43": "pending", "44": "pending"}
    assert not (tmp_path / "progress.sqlite").exists()


def test_summary_rechecks_saved_figures_for_database_success(tmp_path):
    import sqlite3

    from ttvsurvey.ffi_batch import SEARCH_REVISION, main, product

    manifest = tmp_path / "manifest.csv"
    pd.DataFrame([dict(tic_id="42", gaia_dr3_id="100", sector=1, pipeline="qlp")]).to_csv(manifest, index=False)
    with sqlite3.connect(tmp_path / "progress.sqlite") as db:
        db.execute("CREATE TABLE groups (tic, pipeline, gaia, sectors, status, error, cadence_groups, vetted)")
        db.execute("INSERT INTO groups VALUES ('42','qlp','100','[1]','ok','',1,0)")
    folder = tmp_path / "TIC42/qlp/1800s"
    folder.mkdir(parents=True)
    (folder / "blind.json").write_text(json.dumps(dict(
        tic_id="42", gaia_dr3_id="100", pipeline="qlp", sectors=[1], cadence_s=1800,
        quicklook_revision=SEARCH_REVISION, products=[product("42", 1, "qlp")[0].name],
        figures=["blind_tls.png"], status="ok", vetted=False,
    )))
    args = ["--summary-only", "--manifest", str(manifest), "--output", str(tmp_path)]
    main(args)
    assert json.loads((tmp_path / "summary.json").read_text())["groups_pending"] == 1
    (folder / "blind_tls.png").touch()
    main(args)
    assert json.loads((tmp_path / "summary.json").read_text())["groups_successful"] == 1
