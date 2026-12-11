"""Extract Nabbie et al. (2026) timing measurements and published TTV hosts."""
import json
import pandas as pd

from ttvsurvey.config import ROOT, RESULTS_DIR
from ttvsurvey.holczer import source
from ttvsurvey.signals import clean_tic

PAPER = "https://doi.org/10.3847/1538-4365/ae7a34"
BASE = "https://content.cld.iop.org/journals/0067-0049/285/1/31/revision1/"


def extract(out):
    cache = ROOT / "cache/nabbie2026"
    cache.mkdir(exist_ok=True, parents=True)
    hashes = {}
    records = {}
    for number in (4, 5):
        path = cache / f"table{number}.txt"
        hashes[path.name] = source(path, BASE + f"apjsae7a34t{number}_mrt.txt", {})
        records[number] = [line for line in path.read_text().splitlines() if line[4:13].strip().isdigit()]
        indices = [int(line[:3]) for line in records[number]]
        if indices != list(range(len(indices))):
            raise ValueError(f"Incomplete or repeated rows in Table {number}")
    periods = {(line[4:13].strip(), line[14:26].strip()): float(line[27:39]) for line in records[5]}
    # Table 5 omits some systems and uses aliases for others. For these,
    # infer a matching period from the first and last published epochs.
    for key in {(r[4:13].strip(), r[14:26].strip()) for r in records[4]} - periods.keys():
        points = sorted((int(r[27:31]), float(r[32:45])) for r in records[4]
                        if (r[4:13].strip(), r[14:26].strip()) == key)
        (first, t1), (last, t2) = points[0], points[-1]
        periods[key] = (t2-t1)/(last-first) if last > first else float("nan")
    archive = pd.read_csv(RESULTS_DIR / "benchmarks.csv").rename(columns={"pl_name":"planet","pl_orbper":"period"})
    agol = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv").rename(columns={"planet_id":"planet"})
    planets = pd.concat([archive, agol]).dropna(subset=["tic_id","planet","period"]).drop_duplicates("planet")
    planets["tic_id"] = planets.tic_id.map(clean_tic)
    rows = []
    for line in records[4]:
        tic, toi = line[4:13].strip(), line[14:26].strip()
        period = periods[tic, toi]
        hits = planets[planets.tic_id.eq(tic) & (planets.period / period - 1).abs().lt(0.005)]
        rows.append(dict(tic_id=tic, toi=toi, planet=hits.planet.iloc[0] if len(hits)==1 else None,
                         epoch=int(line[27:31]), tc_bjd=float(line[32:45]), tc_err_days=float(line[46:53]),
                         sector_folded={"Y":True,"N":False}[line[54]]))
    times = pd.DataFrame(rows)
    times.to_csv(out / "nabbie2026_times.csv", index=False)
    hosts = times[["tic_id","toi"]].drop_duplicates()
    hosts.to_csv(ROOT / "data/published/nabbie2026_ttv_hosts.csv", index=False)
    epochs = pd.read_csv(RESULTS_DIR / "agol2025_epochs.csv")
    pairs = []
    for r in times[~times.sector_folded & times.planet.notna()].itertuples():
        matches = epochs[epochs.planet_id.eq(r.planet) & (epochs.tc_bjd - r.tc_bjd).abs().lt(periods[r.tic_id, r.toi]/4)]
        for m in matches.itertuples():
            pairs.append(dict(planet=r.planet, toi=r.toi, sector=m.sector, tc_bjd=m.tc_bjd,
                              err_days=m.tc_err, published_bjd=r.tc_bjd, published_err_days=r.tc_err_days,
                              diff_min=(m.tc_bjd-r.tc_bjd)*1440, published_epoch=r.epoch))
    pd.DataFrame(pairs).to_csv(out / "nabbie2026_agol_comparison.csv",index=False)
    summary = dict(reference=PAPER, sha256=hashes, sectors=[1,69], published_hosts=hosts.tic_id.nunique(),
                   timing_rows=len(times), individual=int((~times.sector_folded).sum()), paired_epochs=len(pairs),
                   benchmark_planets=times.planet.nunique(), paired_planets=len({r["planet"] for r in pairs}))
    (out / "nabbie2026_source.json").write_text(json.dumps(summary,indent=2)+"\n")
    return times.groupby("planet").size().to_dict()
