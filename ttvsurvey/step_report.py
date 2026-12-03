"""Steps 7-8: independent reduction, figures, novelty log and ranked shortlist.

Two hand-written logs gate the shortlist, because neither can be automated:
``data/inspection_log.csv`` (planet_id, credible_transit, vetting_ok, notes) and
``data/novelty_log.csv`` (planet_id, checked_date, previously_reported,
references, notes). A signal missing from either is never ranked.
"""

from __future__ import annotations

import logging
from datetime import date

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time
from quicklook.ttv import TransitTime, cycle_count_solutions, linear_ephemeris

from ttvsurvey import lightcurves as lcm
from ttvsurvey.blends import blend_failures
from ttvsurvey.config import BTJD_OFFSET, RESULTS_DIR, ROOT, SETTINGS
from ttvsurvey.ranking import false_alarm_rate, rank_candidates
from ttvsurvey.step_timing import ephemeris, first_light_curve, slug
from ttvsurvey.timing import time_planet

LOG = logging.getLogger(__name__)
FIGURES = RESULTS_DIR / "figures"
DATA = ROOT / "data"
MIN_SHARED = 3
MIN_AGREEMENT = 0.5
MAX_PANELS = 24
SECURE_PROBABILITY = 0.9
CANDIDATE_COLUMNS = ["rank", "tier", "tic_id", "gaia_dr3_id", "planet_id", "aliases", "cluster", "age_myr", "age_source", "probability", "sectors", "cadence_s", "author", "n_timed", "n_covered", "ref_period", "ref_t0_bjd", "time_standard", "amplitude_min", "pvalue", "pvalue_robust", "n_usable_visits", "local_visit_pvalue", "selected_by", "cycle_alternatives", "false_alarm_rate", "false_alarm_upper95", "n_controls", "novelty_references", "vetting_notes", "next_window_utc", "next_window_err_d", "light_curve", "oc_figure"]


def _transits(epochs: pd.DataFrame) -> tuple[TransitTime, ...]:
    return tuple(
        TransitTime(int(r.epoch), r.tc_bjd, r.tc_err, r.duration_h / 24, r.depth, r.snr)
        for r in epochs.itertuples()
    )


def next_window(epochs: pd.DataFrame, after_bjd: float, amplitude_days: float):
    """(mid-time BJD, uncertainty in days) of the first transit after ``after_bjd``."""
    times = tuple(
        TransitTime(int(r.epoch), r.tc_bjd, r.tc_err, 0.1, 0.01, 10.0)
        for r in epochs.itertuples()
    )
    eph = linear_ephemeris(times)
    n = int(np.ceil((after_bjd - eph.t0) / eph.period))
    err = np.sqrt(eph.t0_err**2 + (n * eph.period_err) ** 2 + amplitude_days**2)
    return eph.t0 + n * eph.period, float(err)


def independent_agreement(
    primary: pd.DataFrame, other: pd.DataFrame, alt_pvalue: float
) -> tuple[bool, float, int]:
    """(confirmed, O-C correlation, shared epochs) for a second extraction."""
    shared = primary.merge(other, on="epoch", suffixes=("_a", "_b"))
    if len(shared) < MIN_SHARED:
        return False, np.nan, len(shared)
    r = float(np.corrcoef(shared.oc_min_a, shared.oc_min_b)[0, 1])
    return bool(alt_pvalue < SETTINGS.pvalue_max and r > MIN_AGREEMENT), r, len(shared)


def _second_reduction(row, siblings: list[dict], epochs: pd.DataFrame) -> dict:
    lc = first_light_curve(int(row.tic_id), skip=row.author)
    if lc is None:
        return {"independent_author": "none", "independent_confirmation": False}
    ephem = ephemeris(row)
    others = [ephemeris(pd.Series(s)) for s in siblings]
    timing = time_planet(lc.time, lcm.detrend(lc, others, ephem.duration), ephem)
    ok, r, shared = independent_agreement(epochs, timing.epochs, timing.summary["pvalue"])
    return {
        "independent_author": lc.meta["author"],
        "independent_confirmation": ok,
        "independent_pvalue": timing.summary["pvalue"],
        "independent_r": r,
        "independent_shared": shared,
    }


def _figure(row, epochs: pd.DataFrame) -> str:
    """O-C diagram plus individual transit panels (raw and flattened)."""
    lc = first_light_curve(int(row.tic_id))
    ephem = ephemeris(row)
    flat = lcm.detrend(lc, [ephem], ephem.duration)
    order = np.argsort(-np.abs(epochs.oc_min / (epochs.tc_err * 1440)).to_numpy())
    shown = epochs.iloc[np.sort(order[:MAX_PANELS])]
    cols = 4
    rows = int(np.ceil(len(shown) / cols))
    fig = plt.figure(figsize=(4 * cols, 3 + 3.2 * rows))
    grid = fig.add_gridspec(rows + 1, cols)
    top = fig.add_subplot(grid[0, :])
    top.errorbar(epochs.epoch, epochs.oc_min, epochs.tc_err * 1440, fmt="o", color="#14532d")
    top.axhline(0, color="grey", lw=0.8)
    top.set(xlabel="epoch", ylabel="O-C [min]", title=f"{row.planet_id} ({lc.meta['author']})")
    for i, item in enumerate(shown.itertuples()):
        raw_ax = fig.add_subplot(grid[1 + i // cols, i % cols])
        tc = item.tc_bjd - BTJD_OFFSET
        near = np.abs(lc.time - tc) < 3 * ephem.duration
        hours = (lc.time[near] - tc) * 24
        raw = lc.flux[near]
        raw_ax.plot(hours, raw / np.nanmedian(raw), ".", ms=2, color="#9a3412", label="raw")
        offset = 1 - 2.5 * max(item.depth, 0.002)
        raw_ax.plot(hours, flat[near] - 1 + offset, ".", ms=2, color="#1e3a8a", label="flat")
        raw_ax.axvline(0, color="k", lw=0.6)
        raw_ax.axvline(-item.oc_min / 60, color="grey", ls=":", lw=1)
        raw_ax.set_title(f"E={item.epoch} O-C={item.oc_min:.1f} min {item.quality_flags or ''}", fontsize=8)
    fig.tight_layout()
    path = FIGURES / f"{slug(row.planet_id)}.png"
    fig.savefig(path, dpi=80)
    plt.close(fig)
    return str(path.relative_to(ROOT))


def _log(name: str, columns: list[str]) -> pd.DataFrame:
    path = DATA / name
    if not path.exists():
        return pd.DataFrame(columns=columns)
    return pd.read_csv(path)


def _controls(trials: pd.DataFrame, depth: float, route: str) -> tuple[int, int]:
    constant = trials[(trials.amplitude_min == 0) & (trials.status == "ok")]
    levels = np.array(sorted(constant.depth.unique()))
    nearest = levels[np.argmin(np.abs(np.log(levels) - np.log(max(depth, 1e-5))))]
    cell = constant[constant.depth == nearest]
    return int(cell[route].astype(bool).sum()), len(cell)


def review_rows() -> pd.DataFrame:
    """Every signal that passed a timing route, with automated evidence."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    timing = pd.read_csv(RESULTS_DIR / "discovery_timing.csv", dtype={"tic_id": str})
    all_epochs = pd.read_csv(RESULTS_DIR / "discovery_epochs.csv", dtype={"tic_id": str})
    inventory = pd.read_csv(
        RESULTS_DIR / "inventory_young.csv", dtype={"tic_id": str, "gaia_dr3_id": str}
    )
    trials = pd.read_csv(RESULTS_DIR / "injection_trials.csv")
    passed = timing[
        timing.planet_route_pass.eq(True) | timing.visit_route_pass.eq(True)
    ]
    rows = []
    for record in passed.itertuples():
        matches = inventory[inventory.planet_id == record.planet_id].sort_values(
            "probability", ascending=False
        )
        info = {**matches.iloc[0].to_dict(), **record._asdict()}
        row = pd.Series(info)
        row["duration_h"] = record.duration_h
        row["t0_bjd"], row["period"] = record.ref_t0_bjd, record.ref_period
        epochs = all_epochs[all_epochs.planet_id == record.planet_id].fillna(
            {"quality_flags": ""}
        )
        siblings = inventory[inventory.tic_id == record.tic_id].drop_duplicates("planet_id")
        second = _second_reduction(row, siblings.to_dict("records"), epochs) if len(epochs) else {}
        route = "planet_route_vetted" if record.planet_route_pass is True else "visit_route"
        depth = float(epochs.depth.median()) if len(epochs) else 0.003
        k, n = _controls(trials, depth, route)
        rate, upper, _ = false_alarm_rate(k, n)
        extra = {"next_window_utc": "", "next_window_err_d": np.nan, "oc_figure": "", "cycle_alternatives": 0}
        if len(epochs) >= SETTINGS.min_transits:
            when, err = next_window(
                epochs, Time(date.today().isoformat()).jd, record.amplitude_min / 1440
            )
            extra = {
                "next_window_utc": Time(when, format="jd", scale="tdb").utc.isot,
                "next_window_err_d": err,
                "oc_figure": _figure(row, epochs),
                "cycle_alternatives": len(cycle_count_solutions(_transits(epochs))) - 1,
            }
        rows.append(
            {
                **row.to_dict(),
                **second,
                **extra,
                "selected_by": " + ".join(
                    name for name, ok in (("planet", record.planet_route_pass), ("visit", record.visit_route_pass)) if ok is True
                ),
                "time_standard": "BJD TDB",
                "false_alarm_rate": rate,
                "false_alarm_upper95": upper,
                "n_controls": n,
                "n_visits": int(record.n_usable_visits),
                "light_curve": f"cache/lightcurves/TIC{record.tic_id}_{record.author}.npz",
            }
        )
        LOG.info("reviewed %s", record.planet_id)
    return pd.DataFrame(rows)


def shortlist(review: pd.DataFrame) -> pd.DataFrame:
    """Apply the two manual logs and the ranking rule."""
    inspection = _log("inspection_log.csv", ["planet_id", "credible_transit", "vetting_ok", "notes"])
    novelty = _log(
        "novelty_log.csv",
        ["planet_id", "checked_date", "previously_reported", "references", "notes"],
    )
    if review.empty:
        return pd.DataFrame(columns=CANDIDATE_COLUMNS)
    joined = review.drop(columns=["notes"], errors="ignore").merge(
        inspection, on="planet_id", how="left"
    ).merge(novelty.rename(columns={"notes": "novelty_notes"}), on="planet_id", how="left")
    truthy = lambda s: s.astype(str).str.lower().eq("true")
    timing_pass = joined.planet_route_pass.eq(True) | joined.visit_route_pass.eq(True)
    path = RESULTS_DIR / "blend_checks.csv"
    blended = blend_failures(pd.read_csv(path)) if path.exists() else set()
    rows = joined.assign(
        credible_transit=truthy(joined.credible_transit),
        member_matched=joined.n_competing.eq(0),
        novelty_checked=joined.checked_date.notna(),
        timing_pass=timing_pass,
        vetting_pass=joined.vetting_pass.eq(True)
        & truthy(joined.vetting_ok)
        & ~joined.planet_id.isin(blended),
        previously_reported=truthy(joined.previously_reported),
        independent_confirmation=joined.get("independent_confirmation", pd.Series(False, joined.index)).eq(True),
        membership_secure=(joined.probability >= SECURE_PROBABILITY)
        & joined.n_memberships.eq(1)
        & joined.bad_oc.ne("y")
        & ~joined.age_conflict.astype(bool),
        cycle_resolved=joined.cycle_alternatives.eq(0),
        novelty_references=joined.references,
        vetting_notes=joined.notes,
    )
    return rank_candidates(rows).reindex(columns=CANDIDATE_COLUMNS)


def classify(review: pd.DataFrame, ranked_ids: set, novelty: pd.DataFrame) -> pd.Series:
    """Which published table each reviewed signal belongs to."""
    reported = set(
        novelty[novelty.previously_reported.astype(str).str.lower().eq("true")].planet_id
    )
    ambiguous = (
        review.n_competing.gt(0)
        | review.probability.lt(SECURE_PROBABILITY)
        | review.bad_oc.eq("y")
    )
    labels = np.select(
        [review.planet_id.isin(ranked_ids), review.planet_id.isin(reported), ambiguous],
        ["ranked", "published_recovery", "ambiguous_association"],
        default="rejected_or_unresolved",
    )
    return pd.Series(labels, index=review.index)


def run() -> None:
    review = review_rows()
    ranked = shortlist(review)
    if not review.empty:
        novelty = _log("novelty_log.csv", ["planet_id", "previously_reported"])
        review = review.assign(
            result_table=classify(review, set(ranked.planet_id), novelty)
        )
    review.to_csv(RESULTS_DIR / "review_table.csv", index=False)
    ranked.to_csv(RESULTS_DIR / "candidates.csv", index=False)
    epochs = pd.read_csv(RESULTS_DIR / "discovery_epochs.csv", dtype={"tic_id": str})
    listed = epochs[epochs.planet_id.isin(ranked.planet_id)].rename(
        columns={"tc_err": "tc_err_d", "quality_flags": "rejection_reason"}
    )
    listed.to_csv(RESULTS_DIR / "candidate_epochs.csv", index=False)
    LOG.info("%d signals reviewed, %d ranked", len(review), len(ranked))
