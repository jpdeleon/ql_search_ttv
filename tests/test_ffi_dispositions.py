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
        dict(tic_id="43", gaia_dr3_id="102", sector=1, pipeline="qlp"),
    ])
    statuses = pd.DataFrame([dict(tic="42", pipeline="qlp", status="ok", vetted=1)])
    summarize(catalog, statuses, tmp_path)
    report = json.loads((tmp_path / "summary.json").read_text())
    assert report["planned_pipeline_groups"] == 3
    assert report["ambiguous_pipeline_groups"] == 2
    assert report["groups_pending"] == 1
    assert report["groups_successful"] == report["quicklook_vetted_groups"] == 0
