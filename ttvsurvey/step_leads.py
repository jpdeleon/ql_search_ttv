"""Step 5: time the gallery's saved TLS planet-candidate leads on young members.

Everything is read from local files. Gallery names carry Gaia DR2 identifiers;
a lead is matched only when that identifier equals a selected DR3 member, so
unmatched stars are counted as unresolved, not as non-members. These leads have
not had their transits inspected and never enter the ranking by themselves.
Writes ``leads_timing.csv`` and ``leads_funnel.json``.
"""

from __future__ import annotations

import json
import logging
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from quicklook import h5io

from ttvsurvey.config import GALLERY_DIR, RESULTS_DIR, ROOT
from ttvsurvey.limits import init_worker, worker_count
from ttvsurvey.timing import Ephem, time_planet

LOG = logging.getLogger(__name__)
matplotlib.use("Agg")
GALLERY = GALLERY_DIR / "Perren2023"
MEMBERS = ROOT / "cache" / "members_selected.parquet"


def candidate_files() -> list[Path]:
    """Saved TLS files the gallery vetting marks as planet candidates."""
    tables = [*GALLERY.glob("*_vetted.csv"), *GALLERY.glob("*/*_vetted.csv")]
    vetted = pd.concat([pd.read_csv(t) for t in tables], ignore_index=True)
    names = set(vetted[vetted.disposition.eq("PC")].filename)
    found = {p.name: p for p in sorted(GALLERY.rglob("*_tls.h5")) if p.name in names}
    return [found.get(name, GALLERY / name) for name in sorted(names)]


def time_lead(path: str) -> dict:
    """Time one saved search at its own ephemeris; failures are recorded."""
    row: dict = {"file": Path(path).name}
    try:
        saved = h5io.load(path)
        ephem = Ephem(float(saved["period"]), float(saved["T0"]), float(saved["duration"]))
        time, flux = np.asarray(saved["time_flat"], float), np.asarray(saved["flux_flat"], float)
        good = np.isfinite(time) & np.isfinite(flux)
        summary = time_planet(time[good], flux[good], ephem).summary
        row.update(
            gaia_id=str(saved["gaiaid"]),
            tic_id=str(saved["ticid"]),
            period=ephem.period,
            n_timed=summary["n_timed"],
            planet_route_pass=summary["planet_route_pass"],
            pvalue=summary.get("pvalue"),
            pvalue_robust=summary.get("pvalue_robust"),
            amplitude_min=summary.get("amplitude_min"),
            status="timed" if summary["n_timed"] >= 3 else "too_few_transits",
        )
    except Exception as error:  # noqa: BLE001 - recorded, one file must not stop the rest
        LOG.warning("%s: %s", row["file"], error)
        row["status"] = f"failed: {type(error).__name__}"
    return row


def figure(path: Path, out: Path) -> Path:
    """O-C diagram and folded odd/even transits for one saved search."""
    from matplotlib import pyplot as plt

    saved = h5io.load(str(path))
    ephem = Ephem(float(saved["period"]), float(saved["T0"]), float(saved["duration"]))
    time, flux = np.asarray(saved["time_flat"], float), np.asarray(saved["flux_flat"], float)
    good = np.isfinite(time) & np.isfinite(flux)
    time, flux = time[good], flux[good]
    epochs = time_planet(time, flux, ephem).epochs
    cycle = np.round((time - ephem.t0) / ephem.period).astype(int)
    hours = (time - ephem.t0 - cycle * ephem.period) * 24
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(10, 7))
    top.errorbar(epochs.epoch, epochs.oc_min, epochs.tc_err * 1440, fmt="o", color="#14532d")
    top.axhline(0, color="grey", lw=0.8)
    top.set(xlabel="epoch", ylabel="O-C [min]", title=f"TIC {saved['ticid']}  P={ephem.period:.5f} d")
    for parity, color, label in ((0, "#1e3a8a", "even"), (1, "#9a3412", "odd")):
        near = (np.abs(hours) < 4 * ephem.duration * 24) & (cycle % 2 == parity)
        bottom.plot(hours[near], flux[near], ".", ms=2, color=color, label=label)
    bottom.set(xlabel="hours from linear ephemeris", ylabel="flattened flux")
    bottom.legend()
    fig.tight_layout()
    out.mkdir(parents=True, exist_ok=True)
    target = out / f"TIC{saved['ticid']}.png"
    fig.savefig(target, dpi=90)
    plt.close(fig)
    return target


def _gaia_id(path: Path) -> str:
    parts = path.name.split("_")[0].split("-")
    return parts[-1] if parts[:2] == ["Gaia", "DR2"] else ""


def run(workers: int = 30) -> None:
    files = candidate_files()
    members = pd.read_parquet(MEMBERS)
    best = members.sort_values("probability", ascending=False).drop_duplicates("gaia_dr3_id")
    ids = set(best.gaia_dr3_id.astype(str))
    matched = [p for p in files if _gaia_id(p) in ids]
    with ProcessPoolExecutor(max_workers=worker_count(workers), initializer=init_worker) as pool:
        rows = list(pool.map(time_lead, map(str, matched)))
    out = pd.DataFrame(rows)
    if "gaia_id" in out:
        columns = ["gaia_dr3_id", "cluster", "probability", "age_myr"]
        out = out.merge(
            best[columns].rename(columns={"gaia_dr3_id": "gaia_id"}), on="gaia_id", how="left"
        )
    out.to_csv(RESULTS_DIR / "leads_timing.csv", index=False)
    timed = out[out.status == "timed"] if len(out) else out
    passed = timed[timed.planet_route_pass.astype(bool)] if len(timed) else timed
    paths = {p.name: p for p in matched}
    for name in passed.file if len(passed) else []:
        figure(paths[name], RESULTS_DIR / "figures" / "leads")
    funnel = {
        "candidate_files": len(files),
        "matched_young_member": len(matched),
        "unmatched_or_unresolved": len(files) - len(matched),
        "timed": len(timed),
        "planet_route_pass_files": len(passed),
        "planet_route_pass_stars": int(passed.gaia_id.nunique()) if len(passed) else 0,
    }
    (RESULTS_DIR / "leads_funnel.json").write_text(json.dumps(funnel, indent=2))
    LOG.info("%s", funnel)
