"""Step 4: freeze the young-cluster member list and its audit table."""

from __future__ import annotations

import json
import logging

import pandas as pd

from ttvsurvey.clusters import apply_cuts, combine_ages, normalize_name
from ttvsurvey.config import (
    GALLERY_DIR,
    RESULTS_DIR,
    ROOT,
    UCC_CHECKSUMS,
    UCC_DIR,
    UCC_DOI,
    settings_dict,
)
from ttvsurvey.provenance import md5_file

LOG = logging.getLogger(__name__)


def _verify_ucc() -> None:
    for name, expected in UCC_CHECKSUMS.items():
        found = md5_file(UCC_DIR / name)
        if found != expected:
            raise ValueError(f"{name}: md5 {found} does not match release {UCC_DOI}")


def _age_estimates() -> pd.DataFrame:
    cat = pd.read_csv(UCC_DIR / "UCC_cat.csv")
    ucc = pd.DataFrame(
        {
            "cluster": cat["name"].map(normalize_name),
            "age_myr": cat["Age_[Myr]"],
            "age_lo": cat["Age_[Myr]"] - cat["Age_STDDEV"],
            "age_hi": cat["Age_[Myr]"] + cat["Age_STDDEV"],
            "source": "UCC260615",
        }
    )
    he = pd.read_csv(GALLERY_DIR / "He2022b" / "He2022b_tab0.txt", sep=r"\s+")
    other = pd.DataFrame(
        {
            "cluster": he.Cluster.map(normalize_name),
            "age_myr": 10 ** (he.logAge - 6),
            "source": "He2022b",
        }
    )
    return pd.concat([ucc, other[other.cluster.isin(ucc.cluster)]], ignore_index=True)


def load_members() -> pd.DataFrame:
    raw = pd.read_parquet(
        UCC_DIR / "UCC_members.parquet",
        columns=["name", "Source", "probs", "RA_ICRS", "DE_ICRS", "pmRA", "pmDE"],
    )
    return pd.DataFrame(
        {
            "cluster": raw["name"].map(normalize_name),
            "gaia_dr3_id": raw.Source.astype("int64").astype(str),
            "probability": raw.probs,
            "ra": raw.RA_ICRS,
            "dec": raw.DE_ICRS,
            "pmra": raw.pmRA,
            "pmdec": raw.pmDE,
        }
    )


def targets() -> dict:
    """Step 4: freeze the member list and write the audit table."""
    _verify_ucc()
    ages = combine_ages(_age_estimates(), priority=("UCC260615", "He2022b"))
    cat = pd.read_csv(UCC_DIR / "UCC_cat.csv")
    quality = pd.DataFrame(
        {"cluster": cat["name"].map(normalize_name), "bad_oc": cat.bad_oc}
    ).drop_duplicates("cluster")
    members = load_members()
    selected, audit = apply_cuts(members, ages.merge(quality, on="cluster", how="left"))
    cache = ROOT / "cache"
    cache.mkdir(exist_ok=True)
    selected.to_parquet(cache / "members_selected.parquet", index=False)
    audit.to_parquet(cache / "members_audit.parquet", index=False)
    summary = {
        "release_doi": UCC_DOI,
        "checksums_md5": UCC_CHECKSUMS,
        "settings": settings_dict(),
        "membership_rows": len(members),
        "unique_stars": int(members.gaia_dr3_id.nunique()),
        "selected_rows": len(selected),
        "selected_stars": int(selected.gaia_dr3_id.nunique()),
        "selected_stars_below_100myr": int(
            selected[selected.below_100myr].gaia_dr3_id.nunique()
        ),
        "audit_reasons": audit.reason.value_counts().to_dict(),
    }
    (RESULTS_DIR / "targets_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def run() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)
    LOG.info("%s", targets())
