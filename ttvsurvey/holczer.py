"""Extract published Kepler mid-times for the frozen benchmark planet names."""
import hashlib
import json

import pandas as pd
import requests

from ttvsurvey.config import RESULTS_DIR, ROOT
from ttvsurvey.downloads import with_backoff

TABLE_URL = "https://content.cld.iop.org/journals/0067-0049/225/1/9/revision1/apjsaa25b0t3_mrt.txt"
ALIAS_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
QUERY = "select kepoi_name, kepler_name, kepid, koi_period from cumulative where kepler_name is not null"
PAPER = "https://doi.org/10.3847/0067-0049/225/1/9"


def benchmark_periods(folder):
    archive = pd.read_csv(folder / "benchmarks.csv", usecols=["pl_name", "pl_orbper"])
    review = pd.read_csv(folder / "agol2025_planets.csv", usecols=["planet_id", "period"])
    review = review.rename(columns={"planet_id": "pl_name", "period": "pl_orbper"})
    return pd.concat([archive, review], ignore_index=True).dropna().drop_duplicates("pl_name")


def benchmark_koi_names(catalog, planets, frozen):
    """Resolve KOI-host letter names using the host number, planet letter and period."""
    matched = catalog[catalog.kepler_name.isin(planets)].copy()
    candidates = frozen.loc[frozen.pl_name.isin(planets), ["pl_name", "pl_orbper"]].copy()
    ids = candidates.pl_name.str.extract(r"^KOI-(\d+) ([a-z])$")
    candidates["host"] = "K" + ids[0].str.zfill(5)
    candidates["letter"] = ids[1]
    archive = catalog.assign(host=catalog.kepoi_name.str.split(".").str[0],
                             letter=catalog.kepler_name.str.extract(r" ([a-z])$", expand=False))
    joined = candidates.dropna().merge(archive, on=["host", "letter"])
    joined = joined[(joined.koi_period.astype(float) / joined.pl_orbper - 1).abs().lt(0.01)].copy()
    if joined.pl_name.duplicated().any():
        raise ValueError("Multiple KOI signals match one benchmark planet")
    joined["kepler_name"] = joined.pl_name
    return pd.concat([matched, joined[catalog.columns]], ignore_index=True)


def source(path, url, params):
    if not path.exists():
        def get():
            response = requests.get(url, params=params, timeout=120)
            response.raise_for_status()
            return response.content
        body = with_backoff(get)
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(body)
        tmp.replace(path)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract(planets, folder):
    cache = ROOT / "cache" / "holczer2016"
    cache.mkdir(parents=True, exist_ok=True)
    aliases = cache / "confirmed_koi.csv"
    data = cache / "table3.mrt"
    hashes = {aliases.name:source(aliases, ALIAS_URL, {"query":QUERY, "format":"csv"}),
              data.name:source(data, TABLE_URL, {})}
    catalog = pd.read_csv(aliases, dtype=str)
    alias = {}
    frozen = benchmark_periods(RESULTS_DIR)
    matches = benchmark_koi_names(catalog, planets, frozen)
    audit = matches.merge(catalog[["kepoi_name", "kepler_name"]], on="kepoi_name",
                          suffixes=("_benchmark", "_archive"), validate="many_to_one")
    audit.to_csv(folder / "kepler_planet_crosswalk.csv", index=False)
    for row in matches.itertuples():
        if row.kepler_name in planets:
            koi = row.kepoi_name.removeprefix("K").lstrip("0")
            if koi in alias and alias[koi] != row.kepler_name:
                raise ValueError(f"Ambiguous planet name for KOI {koi}")
            alias[koi] = row.kepler_name
    rows = []
    count = 0
    with data.open() as stream:
        for line in stream:
            koi = line[:7].strip()
            if not koi.replace(".", "", 1).isdigit() or len(line.rstrip("\n")) != 96:
                continue
            count += 1
            if koi not in alias:
                continue
            epoch = int(line[8:12])
            expected = float(line[13:24])
            oc_min, err_min = float(line[25:35]), float(line[36:43])
            outlier, overlap = int(line[92:94]), int(line[95:96])
            median_error = line[44:45] == "*"
            rows.append((alias[koi],koi,epoch,2454900 + expected + oc_min / 1440,
                         err_min / 1440,oc_min,median_error,outlier,overlap,
                         err_min > 0 and not (outlier or overlap or median_error)))
    if count != 295187:
        raise ValueError(f"Expected 295187 published timing rows, read {count}")
    table = pd.DataFrame(rows,columns=["planet","koi","published_epoch","tc_bjd_tdb","tc_err_days",
                                     "oc_min","imputed_uncertainty","outlier","overlap","usable"])
    if table.duplicated(["koi","published_epoch"]).any():
        raise ValueError("KOI transit numbers are duplicated")
    table.to_csv(folder / "holczer2016_midtimes.csv.gz",index=False,
                 compression={"method":"gzip","mtime":0})
    meta = dict(source=PAPER, table=TABLE_URL, alias_service=ALIAS_URL, alias_query=QUERY,
                sha256=hashes, published_rows=count, benchmark_rows=len(table),
                benchmark_planets=table.planet.nunique(), usable_rows=int(table.usable.sum()),
                derivation="BJD(TDB) = 2454900 + tn + (O-C in minutes)/1440; published uncertainties in minutes divided by 1440.",
                quality="All matched rows retained. Usable excludes overlaps, outliers, imputed errors and nonpositive uncertainties.",
                photometry="Kepler quarters 1–17, PDC-MAP long cadence")
    (folder / "holczer2016_source.json").write_text(json.dumps(meta,indent=2) + "\n")
    return table.groupby("planet").size()
