import pandas as pd

from ttvsurvey import rowe


def test_koi_alias_requires_host_letter_and_period():
    catalog = pd.DataFrame({"kepler_name": ["Kepler-89 b", "Kepler-89 c", "Kepler-88 b"],
                            "kepoi_name": ["K00094.04", "K00094.02", "K00142.01"],
                            "koi_period": ["3.743", "10.0", "10.916"]})
    frozen = pd.DataFrame({"pl_name": ["KOI-94 b", "KOI-94 c", "KOI-142 c"],
                           "pl_orbper": [3.7432, 3.743, 10.916]})
    names = rowe.holczer.benchmark_koi_names(catalog, set(frozen.pl_name), frozen)
    assert names[["kepler_name", "kepoi_name"]].values.tolist() == [["KOI-94 b", "K00094.04"]]


def test_direct_koi_period_and_timing_offset(tmp_path, monkeypatch):
    monkeypatch.setattr(rowe, "ROOT", tmp_path)
    monkeypatch.setattr(rowe, "RESULTS_DIR", tmp_path)
    archive = tmp_path / "cache/holczer2016"
    archive.mkdir(parents=True)
    (archive / "confirmed_koi.csv").write_text("kepoi_name,kepler_name,kepid,koi_period\n")
    (tmp_path / "benchmarks.csv").write_text("pl_name,pl_orbper\nKOI-1599.01,20\nKOI-1599.02,10\n")
    (tmp_path / "agol2025_planets.csv").write_text("planet_id,period\n")
    literature = tmp_path / "cache/literature_times"
    literature.mkdir()
    lines = []
    for koi in ("1599.01", "1599.02"):
        for epoch, day in enumerate((100, 120), start=1):
            lines.append(f"KOI-{koi:7} {epoch:4d} {day:12.7f} {0.1:13.7f} {0.01:13.7f}\n")
    (literature / "rowe2015_table2.mrt").write_text("".join(lines))
    pd.DataFrame({"koi": ["1599.01"], "usable": [True], "tc_err_days": [0.01],
                  "tc_bjd_tdb": [2455000.1]}).to_csv(tmp_path / "holczer2016_midtimes.csv.gz", index=False)

    counts = rowe.extract({"KOI-1599.01", "KOI-1599.02"}, tmp_path)

    assert counts.to_dict() == {"KOI-1599.01": 2}
    times = pd.read_csv(tmp_path / "rowe2015_midtimes.csv.gz")
    assert times.loc[times.usable, "tc_bjd"].tolist() == [2455000.1, 2455020.1]
    assert len(times.loc[~times.period_verified]) == 2
