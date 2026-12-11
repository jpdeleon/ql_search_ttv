"""Match Rowe et al. (2015) individual Kepler timing fits to the frozen benchmark."""
import json

import numpy as np
import pandas as pd

from ttvsurvey import holczer
from ttvsurvey.config import RESULTS_DIR, ROOT

PAPER = "https://doi.org/10.1088/0067-0049/217/1/16"
TABLE = "https://content.cld.iop.org/journals/0067-0049/217/1/16/revision1/apjs509897t2_mrt.txt"


def extract(planets, folder):
    data = ROOT / "cache/literature_times/rowe2015_table2.mrt"
    data.parent.mkdir(parents=True, exist_ok=True)
    checksum = holczer.source(data, TABLE, {})
    aliases = ROOT / "cache/holczer2016/confirmed_koi.csv"
    catalog = pd.read_csv(aliases, dtype=str)
    # Some frozen benchmark names already identify an individual KOI signal.
    frozen = holczer.benchmark_periods(RESULTS_DIR)
    names = holczer.benchmark_koi_names(catalog, planets, frozen)
    names["koi"] = names.kepoi_name.str[1:].str.lstrip("0")
    direct = frozen[frozen.pl_name.isin(planets) & frozen.pl_name.str.fullmatch(r"KOI-\d+\.\d{2}")].copy()
    direct["koi"] = direct.pl_name.str.removeprefix("KOI-")
    direct = direct.rename(columns={"pl_name": "kepler_name", "pl_orbper": "koi_period"})
    names = pd.concat([names, direct], ignore_index=True).drop_duplicates(["koi", "kepler_name"])
    if names.koi.duplicated().any():
        raise ValueError("Ambiguous NASA KOI crosswalk")
    keep = set(names.koi)
    rows = []
    total = 0
    with data.open() as stream:
        for line in stream:
            if not line.startswith("KOI-"):
                continue
            total += 1
            koi = line[4:11].strip()
            if koi in keep:
                rows.append((koi, int(line[12:16]), float(line[17:29]), float(line[30:43]), float(line[44:57])))
    times = pd.DataFrame(rows, columns=["koi","published_epoch","tn_days","oc_days","tc_err_days"])
    times = times.merge(names[["koi","kepler_name","koi_period"]], on="koi", validate="many_to_one")
    times = times.rename(columns={"kepler_name":"planet", "koi_period":"catalog_period"}).sort_values(["koi","published_epoch"])
    if times.duplicated(["koi","published_epoch"]).any():
        raise ValueError("Duplicate transit number in Rowe timing table")
    times["catalog_period"] = times.catalog_period.astype(float)
    times["tc_bjd"] = 2454900 + times.tn_days + times.oc_days
    groups = times.groupby("koi")
    spacing = groups.tn_days.diff() / groups.published_epoch.diff()
    times["tabulated_period"] = spacing.groupby(times.koi).transform("median")
    times["period_verified"] = (times.tabulated_period / times.catalog_period - 1).abs().lt(0.01)
    times["usable"] = (times.period_verified & times.tc_err_days.gt(0)
                       & times.tc_err_days.lt(times.catalog_period / 4)
                       & times.oc_days.abs().lt(times.catalog_period / 4))
    times.to_csv(folder / "rowe2015_midtimes.csv.gz", index=False, compression={"method":"gzip","mtime":0})

    # Check the sign and zero point on events where the two conventions diverge.
    other = pd.read_csv(folder / "holczer2016_midtimes.csv.gz", dtype={"koi":str})
    other = other[other.usable & other.tc_err_days.lt(0.02)]
    selected = times[times.usable & times.tc_err_days.lt(0.02) & times.oc_days.abs().between(0.015, 0.2)].copy()
    selected["linear_bjd"] = 2454900 + selected.tn_days
    pairs = pd.merge_asof(selected.sort_values("linear_bjd"), other[["koi","tc_bjd_tdb"]].sort_values("tc_bjd_tdb"),
                          by="koi", left_on="linear_bjd", right_on="tc_bjd_tdb", direction="nearest", tolerance=0.3)
    pairs = pairs.dropna(subset=["tc_bjd_tdb"])
    differences = {label:float(np.median(abs(pairs.linear_bjd + sign * pairs.oc_days - pairs.tc_bjd_tdb)) * 1440)
                   for label, sign in (("subtract_oc",-1), ("linear_only",0), ("add_oc",1))}
    if not differences["add_oc"] < differences["linear_only"] < differences["subtract_oc"]:
        raise ValueError("Rowe time reconstruction failed the Holczer cross-check")
    meta = dict(source=PAPER, table=TABLE, sha256=checksum, published_rows=total,
                matched_rows=len(times), usable_rows=int(times.usable.sum()),
                matched_planets=times.planet.nunique(), usable_planets=times.loc[times.usable,"planet"].nunique(),
                alias_source=holczer.ALIAS_URL, alias_query=holczer.QUERY,
                direct_koi_period_source="results/benchmarks.csv (exact planet-specific KOI)",
                derivation="The tn column follows a linear ephemeris. Measured BJD = 2454900 + tn + TTVn. Errors are in days.",
                quality="KOI period spacings must match NASA within 1%; uncertainty must be positive and both uncertainty and absolute O-C below a quarter period.",
                comparison="Same Kepler photons. Compared nearest Holczer timing within 0.3 days, both errors below 0.02 days, absolute Rowe O-C 0.015 to 0.2 days.",
                crosscheck_rows=len(pairs), median_absolute_difference_minutes=differences)
    (folder / "rowe2015_source.json").write_text(json.dumps(meta,indent=2)+"\n")
    return times[times.usable].groupby("planet").size()
