import json
import subprocess

import pytest

from ttvsurvey import stitched_batch


@pytest.mark.parametrize("second_status", ["ok", "failed"])
def test_retry_fit_failure_with_successful_process_exit(tmp_path, monkeypatch, second_status):
    products = ["sector1.fits"]
    monkeypatch.setitem(stitched_batch.RUN_OUTPUTS, "calibration", tmp_path)
    checkpoint = tmp_path / "TIC42" / "trial_00.json"
    attempted = []

    def worker(command, **kwargs):
        status = second_status if attempted else "failed"
        attempted.append(status)
        result = {"products": products, "status": status, "period": 3.0}
        if status == "failed":
            result.update(error="Timing fit failed", error_type="ValueError")
        checkpoint.write_text(json.dumps(result))
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(stitched_batch.subprocess, "run", worker)
    result = stitched_batch.run_one(("calibration", "42", 0, tmp_path / "products.csv", products, 60))
    assert attempted == ["failed", second_status]
    assert result == json.loads(checkpoint.read_text())
    assert result["status"] == second_status
    if second_status == "failed":
        assert result["period"] == 3.0
        assert result["error"] == "Timing fit failed"
        assert result["attempts"] == 2


def test_inventory_includes_prefetch_and_keeps_shared_product(tmp_path, monkeypatch):
    from ttvsurvey import stitched_search

    monkeypatch.setattr(stitched_search, "ROOT", tmp_path)
    monkeypatch.setattr(stitched_search, "LIGHTKURVE_CACHE", tmp_path / "shared")
    local = tmp_path / "cache/spoc_prefetch/products"
    local.mkdir(parents=True)
    names = [f"tess2020000000000-s000{s}-0000000000000042-0100-s" for s in (1, 2)]
    for name in names:
        (local / (name + "_lc.fits")).touch()
    shared = tmp_path / "shared/TESS" / names[0] / (names[0] + "_lc.fits")
    shared.parent.mkdir(parents=True)
    shared.touch()
    assert stitched_search.product_index({"42"}) == {
        ("42", 1): shared, ("42", 2): local / (names[1] + "_lc.fits")
    }


def test_only_officially_absent_sectors_are_excluded(tmp_path, monkeypatch):
    import pandas as pd
    from ttvsurvey import spoc_prefetch

    monkeypatch.setattr(spoc_prefetch, "CACHE", tmp_path)
    (tmp_path / "manifests").mkdir()
    (tmp_path / "manifests/S001.txt").write_text("tess2020000000000-s0001-0000000000000042-0100-s_lc.fits")
    table = pd.DataFrame({"tic_id": ["42", "52", "52", "52"], "sector": [1, 1, 2, 3],
                          "product": [None, None, None, "cached.fits"]})
    assert spoc_prefetch.published_availability(table).tolist() == [
        "pending", "absent_from_sector_manifest", "pending", "cached"
    ]


def test_blind_injection_recovery_requires_significant_peak_and_correct_timing_period(tmp_path):
    import pandas as pd
    from ttvsurvey.step_blind import SDE_MIN

    folder = tmp_path / "TIC42"
    folder.mkdir()
    for index, sde, timing_class in [(0, SDE_MIN - 0.1, "P"), (1, SDE_MIN, "mismatch")]:
        row = dict(status="ok", period=3.0, depth=0.001, amplitude_min=0,
                   period_class="P", timing_period_class=timing_class, sde=sde,
                   raw_detected=True, vetted=True)
        (folder / f"trial_{index:02}.json").write_text(json.dumps(row))
    pd.DataFrame({"tic_id": ["42"] * 36, "trial_index": range(36), "baseline_days": [200] * 36,
                  "amplitude_min": [0, 0, 10, 30] * 9, "super_period": [180] * 36,
                  "first_covered_rotation_phase": [0.25] * 36, "cadence_s": [120] * 36}).to_csv(
                      tmp_path / "injection_plan.csv", index=False)
    stitched_batch.calibration_bins(tmp_path, ["42"])
    bins = pd.read_csv(tmp_path / "recovery_by_bin.csv")
    cell = bins.query("period == 3 and depth == 0.001 and amplitude_min == 0").iloc[0]
    assert cell.successful == cell.period_exact == cell.vetted == 2
    assert cell.blind_period_recovered == cell.vetted_at_true_period == 1
    assert cell.blind_and_vetted_at_true_period == 0
    assert cell.blind_and_raw_at_true_period == 0
    timing = pd.read_csv(tmp_path / "timing_recovery.csv")
    assert timing.raw_detected.all() and timing.matched_epochs.isna().all()
    assert cell.flagged_hosts == cell.fully_assessed_hosts == cell.flagged_fully_assessed_hosts == 1
    assert cell.fully_assessed_host_flag_upper95 == 1
    assert cell.fully_assessed_hosts_vetted_at_true_period == 1
    assert cell.fully_assessed_host_true_period_upper95 == 1
    assert cell.fully_assessed_host_flag_fraction == 1
    assert cell.blind_and_vetted_at_true_period_fraction == 0
    conditions = pd.read_csv(tmp_path / "recovery_by_observing_conditions.csv")
    assert conditions.groupby("dimension").planned.sum().eq(36).all()
    assert conditions.groupby("dimension").flagged.sum().eq(2).all()
    assert conditions.groupby("dimension").pending.sum().eq(34).all()
