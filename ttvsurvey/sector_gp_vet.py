"""Vet flagged sector searches from saved empirical-null and timing measurements.

Run with python -m ttvsurvey.sector_gp_vet. The original vetted.csv is the
historical comparison sample. Updated verdicts go to empirical_vetted.csv.
"""
from __future__ import annotations

import argparse
import json
import logging
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from ttvsurvey import sector_gp as sg
from ttvsurvey import sector_gp_null as sgn

from ttvsurvey.config import RESULTS_DIR
from ttvsurvey.signals import clean_tic

LOG = logging.getLogger(__name__)
FAP_CUT = 0.05
MIN_SDE = 7.0


def flagged(runs: pd.DataFrame) -> pd.DataFrame:
    """Star-sectors where Quicklook's raw or vetted TTV test fired on a real signal."""
    fired = runs.ttv_detected.eq(True) | runs.ttv_detected_raw.eq(True)
    keep = fired & (runs.SDE >= MIN_SDE) & runs.ttv_rotation_alias.eq(False)
    return runs[keep].reset_index(drop=True)


AGREE_R = 0.7       # a real TTV: the two timing methods move together
AGREE_CHI2 = 3.0    # and differ by no more than their errors allow


def _detrended(epochs: np.ndarray, oc: np.ndarray, err: np.ndarray) -> np.ndarray:
    """O-C with its weighted linear trend removed (the two methods use different lines)."""
    w = 1.0 / np.maximum(err, 1e-6) ** 2
    coef = np.polyfit(epochs, oc, 1, w=np.sqrt(w))
    return oc - np.polyval(coef, epochs)


def method_agreement(path: str) -> dict:
    """Compare gp-joint mid-times with Quicklook's raw-flux cubic mid-times.

    Both are taken relative to their own fitted line. Returns the Pearson r, the
    reduced chi2 of the difference, the shared epoch count and the cubic visit p-value.
    """
    from quicklook import h5io

    d = h5io.load(path)
    out = {"n_common": 0, "agree_r": np.nan, "diff_chi2": np.nan,
           "local_visit_p": float(d.get("ttv_local_visit_pvalue", np.nan))}
    e1, e2 = np.asarray(d.get("ttv_epochs", [])), np.asarray(d.get("ttv_local_epochs", []))
    if e1.size == 0 or e2.size == 0:
        return out
    usable = np.asarray(d.get("ttv_local_usable", np.ones(e2.size, bool)), bool)
    common = np.intersect1d(e1, e2[usable])
    if common.size < 4:
        out["n_common"] = int(common.size)
        return out
    i1 = np.searchsorted(e1, common)
    i2 = np.array([np.flatnonzero(e2 == c)[0] for c in common])
    oc1 = _detrended(common, np.asarray(d["ttv_oc"])[i1], np.asarray(d["ttv_tc_errs"])[i1])
    err1 = np.asarray(d["ttv_tc_errs"])[i1]
    err2 = np.asarray(d["ttv_local_err"])[i2]
    oc2 = _detrended(common, np.asarray(d["ttv_local_oc"])[i2], err2)
    diff = (oc1 - oc2) / np.sqrt(err1**2 + err2**2)
    out.update(n_common=int(common.size), agree_r=float(np.corrcoef(oc1, oc2)[0, 1]),
               diff_chi2=float(np.sum(diff**2) / (common.size - 2)))
    return out


def empirical_verdict(row: dict) -> str:
    """Screen an individual flag before correcting for the full search family."""
    if row.get("ttv_rotation_alias", False):
        return "rotation_alias"
    if pd.isna(row.get("ttv_null_ran")) or not row["ttv_null_ran"]:
        return "untested"
    if pd.isna(row.get("ttv_null_control_fires")):
        return "untested"
    if row["ttv_null_control_fires"]:
        return "control_fires"
    if row.get("ttv_oc_slope_p", np.nan) < sgn.P_CUT:
        return "follows_slope"
    if row.get("ttv_oc_rotation_p", np.nan) < sgn.P_CUT:
        return "follows_rotation"
    fap = row.get("ttv_null_fap", np.nan)
    if pd.isna(fap) or not 0 < fap <= 1:
        return "untested"
    if fap > FAP_CUT:
        return "empirical_fap"
    if not row.get("n_common", 0) >= 4:
        return "too_few_common_epochs"
    if not (row.get("agree_r", np.nan) >= AGREE_R
            and row.get("diff_chi2", np.nan) <= AGREE_CHI2):
        return "methods_disagree"
    return "passes_screen"


def empirical_table() -> pd.DataFrame:
    """Use both disjoint blind surveys as one Bonferroni family."""
    from ttvsurvey import sector_gp_ext as ext

    keys = ["tic_id", "sector"]
    agreement = ["n_common", "agree_r", "diff_chi2"]
    original = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
    extra = pd.read_csv(ext.OUT / "runs.csv", dtype={"tic_id": str})
    family_size = len(pd.concat([original[keys], extra[keys]]).drop_duplicates())
    reruns = pd.read_csv(sg.OUT / "null_rerun.csv", dtype={"tic_id": str})
    old = pd.read_csv(sg.OUT / "vetted.csv", dtype={"tic_id": str})
    first = reruns.merge(old[keys + agreement], on=keys, validate="one_to_one", how="left")
    new = flagged(extra)
    metrics = []
    for row in new.itertuples():
        folder = ext.RUNS / f"TIC{row.tic_id}" / f"s{row.sector:03d}"
        paths = list(folder.glob("*_tls.h5"))
        if len(paths) != 1:
            raise ValueError(f"Expected one cached timing product in {folder}, found {len(paths)}")
        metrics.append(method_agreement(str(paths[0])))
    new = pd.concat([new, pd.DataFrame(metrics)], axis=1)
    table = pd.concat([first, new], ignore_index=True)
    table["screen"] = [empirical_verdict(row) for row in table.to_dict("records")]
    table["n_searches"] = family_size
    table["fap_bonferroni"] = (family_size * table.ttv_null_fap).clip(upper=1)
    table["survey_candidate"] = (table.screen == "passes_screen") & (table.fap_bonferroni <= FAP_CUT)
    return table[keys + ["tier", "old_verdict", "ttv_null_fap", *agreement, "screen",
                         "n_searches", "fap_bonferroni", "survey_candidate"]]


MANUAL = sg.ROOT / "for_manual_vetting"
MANUAL_INDEX = sg.ROOT / "runs" / "manual_vetting_index.csv"
INDEX_COLUMNS = (
    "tier", "tic_id", "sector", "cluster", "age_myr", "probability", "tmag", "period", "SDE",
    "depth_ppt", "n_ttv_transits", "ttv_pvalue", "ttv_pvalue_robust", "ttv_amplitude",
    "ttv_snr_median", "ttv_detected", "ttv_detected_raw", "Prot_ls", "odd_even_mismatch",
)


def recovery_hosts() -> set[str]:
    """Resolved literature and recovery hosts across the frozen reference samples."""
    # Four Agol systems have no transiting-planet row but do have host IDs.
    # NASA Archive alias lookup: GJ 876, KOI-120, KOI-1822. SIMBAD: CVSO 30
    # (PTFO 8-8695). PSR B1257+12 has no TIC in the archive alias record.
    hosts = {sgn.TOI580_TIC, "188580272", "27187870", "170236331", "264461976"}
    published = pd.read_csv(sg.ROOT / "data/published/nabbie2026_ttv_hosts.csv", dtype=str)
    hosts.update(published.tic_id.dropna().map(clean_tic))
    for name in ("benchmarks", "agol2025_planets"):
        ids = pd.read_csv(RESULTS_DIR / f"{name}.csv", usecols=["tic_id"], dtype=str)
        hosts.update(ids.tic_id.dropna().map(clean_tic))
    gallery = pd.read_csv(RESULTS_DIR / "recovery_gallery.csv", usecols=["product"])
    hosts.update(gallery["product"].str.extract(r"^TIC(\d+)_", expand=False).dropna())
    return hosts - {""}


def benchmark_hosts(include_ffi_controls=True) -> set[str]:
    """Recovery hosts and every host selected as a control."""
    hosts = recovery_hosts()
    ids = pd.read_csv(RESULTS_DIR / "controls.csv", usecols=["tic_id"], dtype=str)
    hosts.update(ids.tic_id.dropna().map(clean_tic))
    observed = RESULTS_DIR / "observed_controls" / "controls.csv"
    if observed.exists():
        matched = pd.read_csv(observed, usecols=["control_tic_id"], dtype=str)
        hosts.update(matched.control_tic_id.dropna().map(clean_tic))
    ffi = RESULTS_DIR / "observed_controls" / "ffi_controls.csv"
    if include_ffi_controls and ffi.exists():
        hosts.update(pd.read_csv(ffi, usecols=["control_tic_id"], dtype=str).control_tic_id.dropna().map(clean_tic))
    return hosts - {""}


FIGURE_TYPES = {".png", ".jpg", ".jpeg", ".svg", ".pdf"}


def copy_figures(source: Path, target: Path) -> None:
    figures = {p.name: p for p in source.iterdir() if p.is_file() and p.suffix.lower() in FIGURE_TYPES}
    target.mkdir(parents=True, exist_ok=True)
    for name, figure in figures.items():
        existing = target / name
        if not existing.exists() or existing.stat().st_mtime_ns != figure.stat().st_mtime_ns or existing.stat().st_size != figure.stat().st_size:
            shutil.copy2(figure, existing)
    for old in target.iterdir():
        if old.is_file() and old.suffix.lower() in FIGURE_TYPES and old.name not in figures:
            old.unlink()


def finish_export(index, dest, index_path, retired):
    """Publish the current index, remove obsolete exported figures, and tally the queue."""
    removed = 0
    checkpoints_removed = 0
    hdf5_removed = 0
    for name in set(index.folder) | set(retired):
        if not re.fullmatch(r"TIC\d+_s\d+", name):
            continue
        folder = dest / name
        checkpoints = folder / ".ipynb_checkpoints"
        if folder.is_symlink() or not folder.is_dir():
            continue
        for product in folder.iterdir():
            if product.suffix.lower() in {".h5", ".hdf5"} and product.is_file():
                product.unlink()
                hdf5_removed += 1
        if checkpoints.is_symlink() or not checkpoints.is_dir():
            continue
        for figure in checkpoints.glob("*-checkpoint.*"):
            if figure.is_file() and figure.suffix.lower() in FIGURE_TYPES:
                figure.unlink()
                checkpoints_removed += 1
        if not any(checkpoints.iterdir()):
            checkpoints.rmdir()
    for name in set(retired) - set(index.folder):
        if not re.fullmatch(r"TIC\d+_s\d+", name):
            continue
        folder = dest / name
        if folder.is_symlink() or not folder.is_dir():
            continue
        for figure in folder.iterdir():
            if figure.is_file() and figure.suffix.lower() in FIGURE_TYPES:
                figure.unlink()
                removed += 1
        if not any(folder.iterdir()):
            folder.rmdir()
    index_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = index_path.with_suffix(".csv.tmp")
    index.to_csv(tmp, index=False)
    tmp.replace(index_path)
    summary = {"star_sectors": len(index), "hosts": int(index.tic_id.nunique()) if len(index) else 0,
               "figures": sum(1 for name in index.folder for p in (dest / name).glob("*")
                              if p.is_file() and p.suffix.lower() in FIGURE_TYPES),
               "screen": index["screen"].fillna("unassessed").value_counts().to_dict() if "screen" in index else {},
               "hdf5_products_removed": hdf5_removed, "retired_folder_figures_removed": removed, "figure_checkpoints_removed": checkpoints_removed,
               "survey_candidates": int(index["survey_candidate"].eq(True).sum()) if "survey_candidate" in index else None}
    index_path.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    LOG.info("Manual vetting export: %s", summary)


def export(cands: pd.DataFrame, dest: Path = MANUAL, vetted: pd.DataFrame | None = None,
           index_path: Path = MANUAL_INDEX) -> Path:
    """Export figures for inspection and write the machine-readable index separately."""
    dest.mkdir(parents=True, exist_ok=True)
    excluded = benchmark_hosts()
    cands = cands.loc[~cands.tic_id.map(clean_tic).isin(excluded)]
    index = cands[[c for c in INDEX_COLUMNS if c in cands]].copy()
    if vetted is not None and not vetted.empty:
        keys = ["tic_id", "sector"]
        index = index.merge(vetted.drop(columns="tier", errors="ignore"), on=keys,
                            how="left", validate="one_to_one")
    index["folder"] = [f"TIC{t}_s{int(s):03d}" for t, s in zip(index.tic_id, index.sector)]
    for row in cands.itertuples():
        src = Path(row.path).parent
        target = dest / f"TIC{row.tic_id}_s{int(row.sector):03d}"
        copy_figures(src, target)
    index = index.sort_values(["tier", "tic_id", "sector"])
    if index_path.exists():
        # Keep historical verdicts and any inspection notes when refreshing the export.
        previous = pd.read_csv(index_path, dtype={"tic_id": str})
        keep = [c for c in previous if c not in index]
        index = index.merge(previous[["folder", *keep]], on="folder", how="left",
                            validate="one_to_one")
    finish_export(index, dest, index_path, [p.name for p in dest.glob("TIC*_s*")])
    return dest


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", nargs="?", default="vet", choices=("vet", "export"))
    if parser.parse_args().action == "export":
        from ttvsurvey import sector_gp_ext as ext

        runs = pd.read_csv(sg.OUT / "runs.csv", dtype={"tic_id": str})
        extra = pd.read_csv(ext.OUT / "runs.csv", dtype={"tic_id": str})
        new = flagged(extra)
        new["path"] = [next((ext.RUNS / f"TIC{t}" / f"s{s:03d}").glob("*_tls.h5"))
                       for t, s in zip(new.tic_id, new.sector)]
        cands = pd.concat([flagged(runs), new], ignore_index=True)
        vetted = empirical_table()
        export(cands, vetted=vetted)
        LOG.info("exported %d flagged star-sectors to %s", len(cands), MANUAL)
        return
    table = empirical_table()
    table.to_csv(sg.OUT / "empirical_vetted.csv", index=False)
    LOG.info("%s", table.screen.value_counts().to_dict())


if __name__ == "__main__":
    main()
