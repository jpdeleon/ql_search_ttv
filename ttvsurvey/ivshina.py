"""Compare individual Ivshina & Winn (2022) timings with the saved native Agol epochs."""
import json
import re

import pandas as pd

from ttvsurvey.config import RESULTS_DIR, ROOT
from ttvsurvey.holczer import source

BASE = "https://content.cld.iop.org/journals/0067-0049/259/2/62/revision1/"
PAPER = "https://doi.org/10.3847/1538-4365/ac545b"


def key(name):
    compact = re.sub(r"[\s_-]+", "", name.casefold())
    return re.sub(r"\d+", lambda m: str(int(m.group())), compact)


def extract(folder):
    archive = pd.read_csv(RESULTS_DIR / "benchmarks.csv").rename(
        columns={"pl_name":"planet", "pl_orbper":"period"})
    agol = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv").rename(columns={"planet_id":"planet"})
    planets = pd.concat([archive,agol]).dropna(subset=["planet","hostname","period"]).drop_duplicates("planet")
    cache = ROOT / "cache/ivshina2022"
    cache.mkdir(parents=True, exist_ok=True)
    hashes = {}
    for n in (3, 4):
        path = cache / f"table{n}.txt"
        hashes[path.name] = source(path, BASE + f"apjsac545bt{n}_mrt.txt", {})
    names = {}
    for line in (cache / "table3.txt").read_text().splitlines():
        if not line[59:73].strip().replace(".", "").isdigit():
            continue
        system, period = line[:14].strip(), float(line[36:48])
        hits = planets[(planets.hostname.map(key).eq(key(system)) | planets.planet.map(key).eq(key(system)))
                       & (planets.period / period - 1).abs().lt(0.005)]
        if len(hits) == 1:
            names[system] = hits.planet.iloc[0]
    rows = []
    for line in (cache / "table4.txt").read_text().splitlines():
        system = line[:14].strip()
        if system not in names:
            continue
        rows.append(dict(planet=names[system], system=system, orbit=int(line[15:20]),
                         midpoint=float(line[21:34]), error_days=pd.to_numeric(line[35:44], errors="coerce"),
                         time_system=line[45:52].strip(), individual=line[53:55].strip()=="1",
                         reference=line[56:].strip()))
    table = pd.DataFrame(rows)
    table.to_csv(folder / "ivshina2022_midtimes.csv", index=False)
    usable = table[table.individual & table.time_system.isin(["BJD_TDB","BJD TDB"]) & table.error_days.gt(0)]
    epochs = pd.read_csv(RESULTS_DIR / "agol2025_epochs.csv")
    pairs = []
    for planet, observed in epochs.groupby("planet_id"):
        lit = usable[usable.planet.eq(planet)]
        if lit.empty:
            continue
        period = float(planets.loc[planets.planet.eq(planet),"period"].iloc[0])
        for epoch in observed.itertuples():
            # Retain all same-cycle reductions; don't silently select the closest residual.
            for pub in lit[(lit.midpoint - epoch.tc_bjd).abs() < period/4].itertuples():
                pairs.append(dict(planet=planet, sector=epoch.sector, tc_bjd=epoch.tc_bjd,
                                  tc_err_days=epoch.tc_err, published_bjd=pub.midpoint,
                                  published_err_days=pub.error_days, reference=pub.reference,
                                  published_orbit=pub.orbit, diff_min=(epoch.tc_bjd-pub.midpoint)*1440,
                                  published_from_same_mission=pub.reference=="This work"))
    compared = pd.DataFrame(pairs, columns=["planet","sector","tc_bjd","tc_err_days","published_bjd",
                            "published_err_days","reference","published_orbit","diff_min","published_from_same_mission"])
    compared.to_csv(folder / "ivshina2022_agol_comparison.csv", index=False)
    summary = dict(paper=PAPER, sha256=hashes, matched_planets=table.planet.nunique(),
                   timing_rows=len(table), individual_bjd_tdb=len(usable),
                   compared_planets=compared.planet.nunique(), paired_measurements=len(compared),
                   distinct_agol_epochs=len(compared.drop_duplicates(["planet","tc_bjd"])),
                   match="Normalized host or planet name and unique period within 0.5%; individual BJD TDB rows only for residuals.")
    (folder / "ivshina2022_source.json").write_text(json.dumps(summary, indent=2)+"\n")
    return table.groupby("planet").size().to_dict()


if __name__ == "__main__":
    extract(RESULTS_DIR / "benchmark_references")
