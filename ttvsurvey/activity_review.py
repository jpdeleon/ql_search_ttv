"""Reassess archived discovery epochs with the same photometry and activity flags."""
import json
import os

import pandas as pd
from quicklook.ttv import TransitTime

from ttvsurvey import lightcurves
from ttvsurvey.config import BTJD_OFFSET, RESULTS_DIR
from ttvsurvey.step_timing import vet
from ttvsurvey.timing import Ephem, Timing
from ttvsurvey.vetting import transit_activity_flags


def run():
    os.environ[lightcurves.CACHE_ONLY] = "1"
    measurements = pd.read_csv(RESULTS_DIR / "discovery_epochs.csv", dtype={"tic_id":str})
    timing = pd.read_csv(RESULTS_DIR / "discovery_timing.csv", dtype={"tic_id":str})
    timing = timing.set_index("planet_id", verify_integrity=True)
    rows, tables = [], []
    for planet, epochs in measurements.groupby("planet_id"):
        record = timing.loc[planet]
        lc = lightcurves.fetch(int(record.tic_id), record.author)
        if lc is None or len(epochs) != record.n_timed:
            raise ValueError(f"Archived inputs unavailable for {planet}")
        times = tuple(TransitTime(epoch=int(r.epoch), tc=r.tc_bjd - BTJD_OFFSET, tc_err=r.tc_err,
                                  duration=r.duration_h / 24, depth=r.depth, snr=r.snr)
                      for r in epochs.itertuples())
        ephem = Ephem(record.ref_period, record.ref_t0_bjd - BTJD_OFFSET, record.duration_h / 24)
        fit = Timing(times, record.beta, record.to_dict(), epochs)
        old = [s.split(";") if s else [] for s in epochs.quality_flags.fillna("")]
        activity, assessed = transit_activity_flags(lc.time, lc.flux, times, return_assessment=True)
        both = [list(dict.fromkeys(a+b)) for a,b in zip(old, activity)]
        historical = vet(lc, ephem, fit, record.prot, old)
        updated = vet(lc, ephem, fit, record.prot, both)
        rows.append(dict(planet_id=planet, tic_id=record.tic_id,
                         timing_route=bool(record.planet_route_pass or record.visit_route_pass),
                         original_vet=record.vetting_pass, reproduced_vet=historical["vetting_pass"],
                         updated_vet=updated["vetting_pass"], flags=updated["flags"]))
        tables.append(epochs.assign(spot_assessed=[a[0] for a in assessed],
                                    flare_assessed=[a[1] for a in assessed], activity_flags=[";".join(a) for a in activity],
                                    updated_quality_flags=[";".join(a) for a in both]))
    out = RESULTS_DIR / "activity_review"
    out.mkdir(exist_ok=True)
    review = pd.DataFrame(rows)
    epochs = pd.concat(tables,ignore_index=True)
    epochs.to_csv(out / "epochs.csv", index=False)
    review.to_csv(out / "signals.csv", index=False)
    summary = dict(archived_signals=len(timing), signals_with_epochs=len(review),
                   epochs=len(epochs), spot_assessed=int(epochs.spot_assessed.sum()),
                   flare_assessed=int(epochs.flare_assessed.sum()), possible_flare=int(epochs.activity_flags.str.contains("possible_flare").sum()),
                   possible_spot_crossing=int(epochs.activity_flags.str.contains("possible_spot_crossing").sum()),
                   original_decision_discrepancies=int((review.original_vet != review.reproduced_vet).sum()),
                   old_vetted_timing_leads=int((review.timing_route & review.original_vet).sum()),
                   updated_vetted_timing_leads=int((review.timing_route & review.updated_vet).sum()))
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary)


if __name__ == "__main__":
    run()
