"""Match fitted BJD(TDB) mid-times from ExoClock DRD to benchmark transit cycles."""
import hashlib
import json
import re
from zipfile import ZipFile

import numpy as np
import pandas as pd
import requests

from ttvsurvey.config import ROOT, RESULTS_DIR
from ttvsurvey.downloads import with_backoff

RELEASE = "https://doi.org/10.17605/OSF.IO/WPJTN"
URL = "https://osf.io/download/xag2w/"
SHA256 = "c108ab9376454ccf23ae4f3df270bf2122f79e850c7a750c5bdfd15bf9bea360"
ARCHIVE = ROOT / "cache/gallery_followup/exoclock_drd_by_planet.zip"


def name_key(name):
    return re.sub(r"[\s_-]", "", name.casefold())


def archive_path():
    """Use the local release, verifying the archive's published checksum."""
    if not ARCHIVE.is_file():
        ARCHIVE.parent.mkdir(parents=True, exist_ok=True)
        tmp = ARCHIVE.with_suffix(".part")
        def download():
            with requests.get(URL, stream=True, timeout=(15, 60)) as reply:
                reply.raise_for_status()
                with tmp.open("wb") as stream:
                    for chunk in reply.iter_content(2**20):
                        stream.write(chunk)
        try:
            with_backoff(download)
            verify(tmp)
            tmp.replace(ARCHIVE)
        finally:
            tmp.unlink(missing_ok=True)
    else:
        verify(ARCHIVE)
    return ARCHIVE


def verify(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    if digest.hexdigest() != SHA256:
        raise ValueError(f"ExoClock DRD checksum mismatch in {path}")


def read_times(path, planets):
    names = {name_key(p): p for p in planets}
    if len(names) != len(planets):
        raise ValueError("Benchmark planet names collide after normalization")
    rows = []
    with ZipFile(path) as release:
        for entry in release.namelist():
            parts = entry.split("/")
            if len(parts) != 3 or parts[0] != "by_planet" or not entry.endswith(".txt"):
                continue
            planet = names.get(name_key(parts[1]))
            if planet is None:
                continue
            fields = {}
            with release.open(entry) as stream:
                for raw in stream:
                    if not raw.startswith(b"#"):
                        continue
                    key, sep, value = raw[1:].decode(errors="replace").strip().partition(":")
                    if sep:
                        fields[key] = value.strip()
                        if key == "Final mid-time uncertainty":
                            break
            tc = float(fields["Final mid-time (BJD_TDB)"])
            err = float(fields["Final mid-time uncertainty"])
            if not np.isfinite(tc) or not np.isfinite(err) or err <= 0:
                raise ValueError(f"Invalid mid-time or uncertainty in {entry}")
            facility = fields.get("Observatory", "")
            mission = re.search(r"_(TESS|KEPLER|K2)\.txt$", entry, re.I)
            source = mission.group(1).upper() if mission else "unclassified"
            if not mission:
                lat = pd.to_numeric(fields.get("Latitude (deg)"), errors="coerce")
                lon = pd.to_numeric(fields.get("Longitude (deg)"), errors="coerce")
                if -90 <= lat <= 90 and -360 <= lon <= 360:
                    source = "ground"
            rows.append(dict(planet=planet, published_bjd=tc, published_err_days=err,
                             source=source, observatory=facility, archive_entry=entry))
    return pd.DataFrame(rows)


def pair_cycles(epochs, times, periods):
    pairs = []
    for planet, obs in times.groupby("planet"):
        measured = epochs[epochs.planet.eq(planet)].dropna(subset=["tc_bjd"]).sort_values("tc_bjd")
        if measured.empty:
            continue
        hits = pd.merge_asof(obs.sort_values("published_bjd"), measured,
                             left_on="published_bjd", right_on="tc_bjd", by="planet",
                             direction="nearest", tolerance=periods[planet] / 4)
        pairs.append(hits.dropna(subset=["tc_bjd"]))
    combined = pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame(
        columns=[*times.columns, "tc_bjd", "epoch", "sector"])
    combined["diff_min"] = (combined.tc_bjd - combined.published_bjd) * 1440
    return combined


def extract(out):
    archive = pd.read_csv(RESULTS_DIR / "benchmarks.csv").rename(columns={"pl_name":"planet", "pl_orbper":"period"})
    agol = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv").rename(columns={"planet_id":"planet"})
    planets = pd.concat([agol, archive]).dropna(subset=["planet"]).drop_duplicates("planet")
    periods = planets.set_index("planet").period
    times = read_times(archive_path(), set(periods.index))
    times.to_csv(out / "exoclock_drd_midtimes.csv.gz", index=False, compression={"method":"gzip", "mtime":0})
    epochs = pd.read_csv(RESULTS_DIR / "agol2025_epochs.csv").rename(columns={"planet_id":"planet"})
    agol_pairs = pair_cycles(epochs[["planet","epoch","sector","tc_bjd","tc_err","author"]], times, periods)
    agol_pairs.to_csv(out / "exoclock_drd_agol_comparison.csv", index=False)
    from ttvsurvey.gallery_followup import TARGETS
    gallery = pd.concat([
        pd.read_csv(RESULTS_DIR / "recovery_epochs" / (planet.replace(" ", "_") + "_targeted.csv")).assign(planet=planet)
        for planet in TARGETS
    ])
    gallery_pairs = pair_cycles(gallery[["planet","epoch","tc_bjd"]], times, periods)
    gallery_pairs.to_csv(out / "exoclock_drd_gallery_comparison.csv", index=False)
    summary = dict(release=RELEASE, file=URL, sha256=SHA256, matched_planets=times.planet.nunique(),
                   published_fits=len(times), fitted_time_standard="BJD_TDB", same_cycle_window="P/4",
                   agol_measurement_pairs=len(agol_pairs), agol_ground_pairs=int(agol_pairs.source.eq("ground").sum()),
                   gallery_measurement_pairs=len(gallery_pairs))
    (out / "exoclock_drd_source.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary)
    return times.groupby("planet").size().to_dict()


if __name__ == "__main__":
    destination = RESULTS_DIR / "benchmark_references"
    destination.mkdir(parents=True, exist_ok=True)
    extract(destination)
