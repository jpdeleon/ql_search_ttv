"""Check TOI-1136 b using early published transits and disjoint test sectors."""
import json
from dataclasses import replace
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from ttvsurvey import agol_rebenchmark as benchmark
from ttvsurvey import lightcurves
from ttvsurvey.config import ROOT, RESULTS_DIR
from ttvsurvey.step_timing import BTJD_OFFSET
from ttvsurvey.stitched_search import SEARCH_REVISION


def run():
    import quicklook

    clone = Path(quicklook.__file__).resolve().parent
    revision = subprocess.check_output(["git", "-C", str(clone), "rev-parse", "HEAD"], text=True).strip()
    if revision != SEARCH_REVISION:
        raise ValueError("Expected the Quicklook revision used in the paired benchmark")
    benchmark.offline_worker()
    benchmark.FLATTEN_CACHE = ROOT / "runs/post112/wotan_cache"
    out = ROOT / "benchmarks/ephemeris_checks/TOI-1136_b"
    out.mkdir(parents=True, exist_ok=True)
    planets = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv", dtype={"tic_id":str})
    planet = planets[planets.planet_id.eq("TOI-1136 b")].iloc[0].copy()
    planet["author"] = "SPOC"
    refs = pd.read_csv(ROOT / "data/published/TOI-1136_b.csv")
    lc = lightcurves.fetch(int(planet.tic_id), planet.author)
    sectors = [21, 22, 41, 48]
    in_test = np.isin(lc.sector, sectors)
    test = replace(lc, time=lc.time[in_test], flux=lc.flux[in_test], sector=lc.sector[in_test],
                   momentum_dumps=np.array([]), meta={**lc.meta, "sectors":sectors})
    train_times = lc.time[np.isin(lc.sector, [14, 15])] + BTJD_OFFSET
    train = refs[refs.tc_bjd.between(train_times.min(), train_times.max())]
    assert len(train) == 12 and train.tc_bjd.max() < test.time.min() + BTJD_OFFSET
    origin = train.tc_bjd.iloc[0]
    period, offset = np.polyfit(train.published_epoch, train.tc_bjd-origin, 1, w=1/train.tc_err)
    later = pd.concat([refs[refs.tc_bjd.between(test.time[test.sector == s].min() + BTJD_OFFSET,
                                                test.time[test.sector == s].max() + BTJD_OFFSET)] for s in sectors])
    if later.empty or set(train.index) & set(later.index):
        raise ValueError("Invalid test reference sample")
    rows = []
    pairs = []
    predictions = []
    for label in ("frozen", "early_fit"):
        row = planet.copy()
        row["sectors"] = " ".join(map(str, sectors))
        if label == "early_fit":
            row["t0_bjd"], row["period"] = origin+offset, period
        for point in later.itertuples():
            predicted = row.t0_bjd + point.published_epoch * row.period
            diff_min = (point.tc_bjd - predicted) * 1440
            predictions.append(dict(ephemeris=label, published_epoch=point.published_epoch,
                                    predicted_bjd=predicted, published_bjd=point.tc_bjd,
                                    published_err_days=point.tc_err, observed_minus_predicted_min=diff_min,
                                    within_half_duration=abs(diff_min) <= planet.duration_h * 30))
        for method in ("biweight", "gp", "gp-joint"):
            name = f"{label}_{method}"
            result = benchmark.run_arm(row, method, out/name, lc=test, save_times=True)
            result.update(revision=revision, ephemeris=label, method=method, test_sectors=sectors)
            (out/(name+".json")).write_text(json.dumps(result, default=lambda n:n.item(), indent=2)+"\n")
            found = pd.DataFrame(result["epochs"], columns=["tc_bjd","tc_err","epoch"])
            count = 0
            offsets = []
            if not found.empty:
                for point in later.itertuples():
                    delta = found.tc_bjd-point.tc_bjd
                    idx = delta.abs().idxmin()
                    if abs(delta.loc[idx]) >= planet.period/4:
                        continue
                    dt = delta.loc[idx]*1440
                    offsets.append(abs(dt))
                    count += abs(dt) <= planet.duration_h*30
                    pairs.append(dict(ephemeris=label, method=method, published_epoch=point.published_epoch,
                                      published_bjd=point.tc_bjd, published_err_days=point.tc_err,
                                      measured_bjd=found.loc[idx,"tc_bjd"], measured_err_days=found.loc[idx,"tc_err"],
                                      diff_min=dt))
            rows.append(dict(ephemeris=label,method=method,t0_bjd=row.t0_bjd,period=row.period,
                             calibration_epochs=len(train),test_reference_epochs=len(later),timed=result["n_timed"],
                             same_cycle=len(offsets),within_half_duration=count,
                             median_abs_minutes=np.median(offsets) if offsets else None,
                             survey_recovered=result["benchmark_pass"],vetted=result["vetted"]))
            print(name,rows[-1],flush=True)
    pd.DataFrame(rows).to_csv(out/"comparison.csv",index=False)
    pd.DataFrame(predictions).to_csv(out/"predictions.csv",index=False)
    pd.DataFrame(pairs).to_csv(out/"paired_epochs.csv",index=False)
    refs.assign(sample=np.select([refs.index.isin(train.index),refs.index.isin(later.index)],
                                 ["calibration","test"],default="outside")).to_csv(out/"reference_epochs.csv",index=False)


if __name__ == "__main__":
    run()
