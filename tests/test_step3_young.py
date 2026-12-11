"""Step 3: young-host recovery on the saved TOI-6109 product and per planet."""

import pandas as pd
import pytest
from conftest import DURATION, PERIOD, T0, synthetic_lc
from quicklook import h5io

from ttvsurvey import step_recovery, step_recovery_young, step_timing


@pytest.mark.integration
def test_young_recovery_tables(fake_fetch, tmp_path, monkeypatch):
    bench = tmp_path / "bench"
    (bench / "results").mkdir(parents=True)
    lc = synthetic_lc()
    product = {
        "time_flat": lc.time, "flux_flat": lc.flux, "time_raw": lc.time,
        "flux_raw": lc.flux, "period": PERIOD, "T0": T0, "duration": DURATION,
    }
    for tic in ("384984325",):
        h5io.save(str(bench / "results" / f"TIC{tic}_s1_tls.h5"), product)
    published = tmp_path / "published"
    published.mkdir()
    pd.DataFrame(
        {"tc_bjd": [T0 + 2457000.0], "tc_err": [0.001], "reference": "r",
         "shared_photometry": "TESS"}
    ).to_csv(published / "AU_Mic_b.csv", index=False)
    pd.DataFrame({"tc_bjd": [T0 + 2457000.0 + 0.01, T0 + 2457000.0 - PERIOD + 0.04], "tc_err": 0.001,
                  "reference": "test", "shared_photometry": "TESS", "published_epoch": [42, 41]}).to_csv(
        published / "TOI-6109_b.csv", index=False)
    catalog = tmp_path / "catalog"
    catalog.mkdir()
    names = ["TOI-6109 b", "TOI-6109 c", "AU Mic b"]
    pd.DataFrame(
        {
            "pl_name": names, "hostname": "h", "tic_id": "TIC 1", "ra": 1.0, "dec": 1.0,
            "sy_pmra": 0.0, "sy_pmdec": 0.0, "pl_orbper": PERIOD,
            "pl_tranmid": T0 + 2457000.0, "pl_trandur": DURATION * 24,
            "pl_trandep": 1.0, "sy_tmag": 10.0, "ttv_flag": 1,
        }
    ).to_csv(catalog / "nexsci_transiting_all.csv", index=False)
    monkeypatch.setattr(step_recovery, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(step_recovery, "BENCH", bench)
    monkeypatch.setattr(step_recovery, "PUBLISHED", published)
    monkeypatch.setattr(step_recovery_young, "TOI6109_BENCHMARK", tmp_path / "benchmark")
    monkeypatch.setattr(step_recovery_young, "CATALOG_DIR", catalog)
    monkeypatch.setattr(step_recovery_young, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(step_timing, "RUNS_DIR", tmp_path / "runs")

    step_recovery_young.run()

    young = pd.read_csv(tmp_path / "recovery_young.csv").set_index("planet")
    assert young.loc["AU Mic c", "run"] == "not in catalog"
    assert young.loc["AU Mic b", "raw_local_n_matched"] == 1
    visits = pd.read_csv(tmp_path / "recovery_toi6109_visits.csv")
    assert set(visits.planet) == set(names[:2])
    comparison = pd.read_csv(tmp_path / "benchmark/visit_comparison.csv")
    assert set(comparison.planet) == {"TOI-6109 b"}
    assert (tmp_path / "runs/TOI-6109_b/epochs.csv").is_file()
    assert (tmp_path / "midtimes_AU_Mic_b.csv").is_file()
    assert comparison.n_reference.tolist() == [1]
    assert (tmp_path / "benchmark/visit_timing.png").is_file()
    assert comparison.published_median_offset_min.iloc[0] == pytest.approx(14.4, abs=1e-5)
