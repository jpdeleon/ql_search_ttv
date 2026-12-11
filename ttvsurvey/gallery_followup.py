"""Audit ExoFOP follow-up coverage of the two outstanding gallery timing windows."""
from datetime import date, datetime, timedelta
import json
import pandas as pd

from ttvsurvey.config import ROOT, RESULTS_DIR
from ttvsurvey.holczer import source

SITE = "https://exofop.ipac.caltech.edu/tess/"
TARGETS = {"TOI-2202 b":"358107516", "WASP-148 b":"115524421"}


def run():
    cache = ROOT / "cache/gallery_followup"
    cache.mkdir(exist_ok=True, parents=True)
    out = RESULTS_DIR / "benchmark_references"
    out.mkdir(exist_ok=True)
    rows = []
    for planet, tic in TARGETS.items():
        catalog = cache / f"{tic}.json"
        # ExoFOP's JSON selector is a bare query flag.
        url = SITE + f"target.php?id={tic}&json"
        source(catalog, url, {})
        data = json.loads(catalog.read_text())
        epochs = pd.read_csv(RESULTS_DIR / "recovery_epochs" / (planet.replace(" ", "_") + "_targeted.csv"))
        for r in epochs.itertuples():
            day = (datetime(2000,1,1,12)+timedelta(days=r.tc_bjd-2451545)).date()
            # Observations are listed by night, which may straddle a UTC date boundary.
            obs = [o for o in data["time_series"] if abs((date.fromisoformat(o["tsdate"])-day).days)<=1]
            record = dict(planet=planet, epoch=r.epoch, gallery_bjd_tdb=r.tc_bjd, gallery_date=day,
                          gallery_duration_h=r.duration_h, exofop_series_in_catalog=len(data["time_series"]),
                          nearby_series=len(obs), catalog_url=url)
            if not obs:
                rows.append(dict(record, status="no time series listed within one calendar day"))
            for o in obs:
                if o["tstag"] != "457210":
                    rows.append(dict(record, status="listed series requires timing review", tag=o["tstag"]))
                    continue
                files = {str(f["fid"]):f for f in data["files"] if str(f["ftag"])==o["tstag"]}
                for fid in ["1063589", "1063588"]:
                    if fid not in files:
                        raise ValueError("Missing expected follow-up attachment")
                    source(cache / ("file_"+fid), SITE+"get_file.php", {"id":fid})
                notes = (cache/"file_1063589").read_text()
                if not any("Measured Tc" in line and line.split("=")[-1].strip()=="NA" for line in notes.splitlines()):
                    raise ValueError("Observer timing verdict changed")
                times = pd.read_csv(cache/"file_1063588", sep="\t", usecols=["BJD_TDB"]).BJD_TDB
                ingress = r.tc_bjd - r.duration_h / 48
                rows.append(dict(record, status="observer reports no measured midpoint", telescope=o["tstel"],
                                 tag=o["tstag"], ground_frames=times.size, first_ground_bjd=times.min(),
                                 last_ground_bjd=times.max(), minutes_from_last_frame_to_gallery_ingress=(ingress-times.max())*1440,
                                 notes_url=SITE+"get_file.php?id=1063589", photometry_url=SITE+"get_file.php?id=1063588"))
    pd.DataFrame(rows).to_csv(out/"gallery_exofop_coverage.csv",index=False)


if __name__ == "__main__":
    run()
