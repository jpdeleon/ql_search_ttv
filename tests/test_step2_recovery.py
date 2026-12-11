"""Step 2: recovery outcomes, published mid-times and the gallery table."""

import numpy as np
import pandas as pd
import pytest
from conftest import DURATION, PERIOD, T0, synthetic_lc
from quicklook import h5io

from ttvsurvey import published, step_recovery
from ttvsurvey.published import parse_aumic, parse_toi216
from ttvsurvey.recovery import classify_period, compare_midtimes


def test_classify_period_distinguishes_match_alias_and_miss():
    assert classify_period(10.001, 10.0) == "P"
    assert classify_period(20.0, 10.0) == "alias x2"
    assert classify_period(5.0, 10.0) == "alias x0.5"
    assert classify_period(7.3, 10.0) == "mismatch"
    assert classify_period(np.nan, 10.0) == "mismatch"


def test_compare_midtimes_matches_cycles_and_reports_minutes():
    ours = pd.DataFrame({"tc_bjd": [2458000.001, 2458010.0], "tc_err": [0.001, 0.001]})
    published = pd.DataFrame(
        {"tc_bjd": [2458000.0, 2458020.0], "tc_err": [0.001, 0.001]}
    )
    out = compare_midtimes(ours, published, period=10.0)
    assert len(out) == 1
    assert np.isclose(out.diff_min.iloc[0], 1.44, atol=1e-3)
    assert np.isclose(out.diff_err_min.iloc[0], np.hypot(1.44, 1.44), atol=1e-3)


def test_two_telescopes_measuring_one_transit_remain_separate(tmp_path, monkeypatch):
    monkeypatch.setattr(step_recovery, "PUBLISHED", tmp_path)
    monkeypatch.setattr(step_recovery, "RESULTS_DIR", tmp_path)
    ours = pd.DataFrame({"tc_bjd": [2459470.148], "tc_err": [0.001]})
    literature = pd.DataFrame({
        "tc_bjd": [2459470.14753, 2459470.14844], "tc_err": [0.00083, 0.00035],
        "shared_photometry": ["TESS", "CHEOPS"], "reference": "Table A.1",
    })
    literature.to_csv(tmp_path / "WASP-47_b.csv", index=False)
    summary = step_recovery.published_comparison("WASP-47 b", ours, 4.159)
    assert summary["n_matched"] == summary["n_matched_with_errors"] == 1
    assert summary["n_measurement_pairs"] == 2
    matches = pd.read_csv(tmp_path / "midtimes_WASP-47_b.csv")
    assert matches.shared_photometry.tolist() == ["TESS", "CHEOPS"]
    assert np.allclose(matches.diff_min, (ours.tc_bjd.iloc[0] - literature.tc_bjd) * 1440)


def test_compare_midtimes_empty_when_no_shared_cycle():
    ours = pd.DataFrame({"tc_bjd": [2458005.0], "tc_err": [0.001]})
    published = pd.DataFrame({"tc_bjd": [2458000.0], "tc_err": [0.001]})
    assert compare_midtimes(ours, published, period=10.0).empty


def test_gallery_comparison_withholds_ineligible_reference_times(tmp_path, monkeypatch):
    monkeypatch.setattr(step_recovery, "PUBLISHED", tmp_path)
    monkeypatch.setattr(step_recovery, "RESULTS_DIR", tmp_path)
    times = pd.DataFrame({"tc_bjd": [2458000.0, 2458010.0], "tc_err": [0.001, 0.001]})
    times.assign(time_standard=["BJD (time scale unspecified)", "BJD_TDB"],
                 use_for_photometric_comparison=[True, False]).to_csv(tmp_path / "Example_b.csv", index=False)
    result = step_recovery.published_comparison("Example b", times, 10.0)
    assert result == {"published_status": "no eligible photometric reference times", "n_matched": 0}
    assert pd.read_csv(tmp_path / "midtimes_Example_b.csv").empty


def test_parse_toi216_drops_ground_based_times_and_converts_to_bjd():
    lines = [
        "TOI-216c", "Mid-transit times", "1331.2850", "− 0.0008 + 0.0009",
        "LCOGT", "1469.4773", "− 0.0004 + 0.0004", "1504.0360", "− 0.002 + 0.002",
        "Best fit linear ephemeris:", "1324.5911",
    ]
    out = parse_toi216(lines)["TOI-216.01"]
    assert out.tc_bjd.tolist() == [2458331.2850, 2458504.0360]
    assert out.tc_err.tolist() == [0.0009, 0.002]


def test_parse_aumic_keeps_tess_rows_only():
    rows = [
        ["TESS S1#1 a", "8330.3911 ± 0.0009", "10.00"],
        ["Spitzer#1 b", "8525.04509 ± 0.0010", "12.45"],
    ]
    out = parse_aumic(rows)
    assert out.tc_bjd.tolist() == [2458330.3911]
    assert out.tc_err.tolist() == [0.0009]


def test_published_tables_are_written_with_their_reference(tmp_path, monkeypatch):
    toi = (
        '<figure id="a" class="ltx_table"><table><tr><td>TOI-216c</td></tr>\n'
        "<tr><td>Mid-transit times</td></tr>\n<tr><td>1331.2850</td></tr>\n"
        "<tr><td>- 0.0008 + 0.0009</td></tr></table></figure>"
    )
    au = (
        '<figure class="ltx_table"><figcaption>Observed mid-transit times of AU Mic b'
        "</figcaption><table><tr><td>TESS S1#1</td><td>8330.3911 ± 0.0009</td></tr>"
        "</table></figure>"
    )
    monkeypatch.setattr(published, "_get", lambda url: toi if url == published.TOI216 else au)

    published.fetch_all(out=tmp_path)

    assert pd.read_csv(tmp_path / "TOI-216.01.csv").reference.iloc[0] == "arXiv:2102.06754"
    assert pd.read_csv(tmp_path / "AU_Mic_b.csv").tc_bjd.iloc[0] == 2458330.3911


@pytest.mark.integration
def test_gallery_recovery_scores_blind_and_targeted_runs(tmp_path, monkeypatch):
    bench = tmp_path / "bench"
    (bench / "results").mkdir(parents=True)
    pd.DataFrame(
        [
            {"system": "S", "tic": "7", "role": "signal", "planet": "S b",
             "P": PERIOD, "T0": T0, "Tdur_h": DURATION * 24},
            {"system": "gone", "tic": "8", "role": "signal", "planet": "gone b",
             "P": PERIOD, "T0": T0, "Tdur_h": DURATION * 24},
        ]
    ).to_csv(bench / "expected.csv", index=False)
    lc = synthetic_lc()
    product = {
        "time_flat": lc.time, "flux_flat": lc.flux, "time_raw": lc.time,
        "flux_raw": lc.flux, "period": PERIOD, "T0": T0, "duration": DURATION,
    }
    for tic in ("7",):
        h5io.save(str(bench / "results" / f"TIC{tic}_s1_tls.h5"), product)
    table = tmp_path / "published"
    table.mkdir()
    pd.DataFrame(
        {"tc_bjd": [T0 + 2457000.0], "tc_err": [0.001], "reference": "r",
         "shared_photometry": "TESS"}
    ).to_csv(table / "S_b.csv", index=False)
    monkeypatch.setattr(step_recovery, "BENCH", bench)
    monkeypatch.setattr(step_recovery, "PUBLISHED", table)
    monkeypatch.setattr(step_recovery, "RESULTS_DIR", tmp_path)

    step_recovery.run()

    gallery = pd.read_csv(tmp_path / "recovery_gallery.csv")
    assert gallery[gallery.planet == "S b"].period_class.tolist() == ["P", "P"]
    assert (gallery[gallery.planet == "S b"].n_matched == 1).all()
    assert "missing saved photometry" in set(gallery.run)
