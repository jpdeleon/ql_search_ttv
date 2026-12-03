"""Frozen survey settings. Change them before inspecting discovery rankings only."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

BTJD_OFFSET = 2457000.0
MINUTES_PER_DAY = 1440.0

ROOT = Path(__file__).resolve().parents[1]
CATALOG_DIR = ROOT / "catalog"
RESULTS_DIR = ROOT / "results"
RUNS_DIR = ROOT / "runs"
GALLERY_DIR = Path("/ut2/jerome/github/research/project/tql-gallery/gallery")

# README names 10.5281/zenodo.10779488 (240304); that release carries no cluster
# ages, so cluster and member tables both come from the 260615 release.
UCC_DOI = "10.5281/zenodo.20705026"
WAKAI_DIR = Path("/ut2/jerome/github/research/project/wakai/data")
UCC_DIR = WAKAI_DIR / "Perren2023"
UCC_CHECKSUMS = {
    "UCC_cat.csv": "b09c51f12865df0233df8fd90e4a8443",
    "UCC_members.parquet": "39d5affdf141bd4f2dbad6ae00435e15",
}
USER_AGENT = "survey-client/1.0"


@dataclass(frozen=True)
class Settings:
    age_max_myr: float = 1000.0
    young_age_myr: float = 100.0
    probability_min: float = 0.70
    age_conflict_ratio: float = 2.0
    pvalue_max: float = 1e-3
    min_transits: int = 3
    min_visits_visit_route: int = 3
    visit_gap_days: float = 30.0
    snr_median_min: float = 10.0
    period_tolerance: float = 0.01
    holdout_fraction: float = 0.3
    seed: int = 0
    flatten_window_durations: float = 3.0
    flatten_window_min_days: float = 0.3


SETTINGS = Settings()


def settings_dict() -> dict:
    return asdict(SETTINGS)
