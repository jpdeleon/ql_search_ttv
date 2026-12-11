"""Step 8: ranking rule, report gating and command dispatch."""

import sys
import types

import numpy as np
import pandas as pd
import pytest
from conftest import signal_row

import ttvsurvey
from ttvsurvey import __main__ as cli
from ttvsurvey import step_report, step_timing
from ttvsurvey.ranking import rank_candidates
from ttvsurvey.step_report import classify, independent_agreement, next_window


def _row(**kw):
    base = {
        "tic_id": "1",
        "planet_id": "b",
        "timing_pass": True,
        "vetting_pass": True,
        "credible_transit": True,
        "member_matched": True,
        "novelty_checked": True,
        "previously_reported": False,
        "independent_confirmation": True,
        "n_visits": 2,
        "membership_secure": True,
        "cycle_resolved": True,
        "false_alarm_rate": 0.1,
    }
    return {**base, **kw}


def test_rank_assigns_tiers_and_sorts_by_far_then_visits_then_ids():
    rows = pd.DataFrame(
        [
            _row(tic_id="9", independent_confirmation=False, false_alarm_rate=0.0),
            _row(tic_id="3", false_alarm_rate=0.1, n_visits=2),
            _row(tic_id="2", false_alarm_rate=0.1, n_visits=3),
            _row(tic_id="1", vetting_pass=False),
            _row(tic_id="4", previously_reported=True),
            _row(tic_id="5", novelty_checked=False),
        ]
    )
    ranked = rank_candidates(rows)
    assert ranked.tic_id.tolist() == ["2", "3", "9"]
    assert ranked.tier.tolist() == [1, 1, 2]
    assert ranked["rank"].tolist() == [1, 2, 3]


def test_rank_returns_empty_shortlist_with_columns_when_nothing_qualifies():
    ranked = rank_candidates(pd.DataFrame([_row(timing_pass=False)]))
    assert ranked.empty
    assert {"rank", "tier", "tic_id"} <= set(ranked.columns)


def test_next_window_predicts_first_transit_after_the_reference_date():
    epochs = pd.DataFrame(
        {"epoch": [0, 1, 2], "tc_bjd": [100.0, 110.0, 120.0], "tc_err": [0.001] * 3}
    )
    when, err = next_window(epochs, after_bjd=1000.5, amplitude_days=0.0)
    assert np.isclose(when, 1010.0)
    assert 0 < err < 0.1


def test_independent_agreement_needs_significance_and_matching_sign():
    primary = pd.DataFrame({"epoch": range(6), "oc_min": [10, -10, 8, -8, 9, -9]})
    same = primary.assign(oc_min=primary.oc_min * 0.9)
    opposite = primary.assign(oc_min=-primary.oc_min)
    assert independent_agreement(primary, same, alt_pvalue=1e-6)[0]
    assert not independent_agreement(primary, opposite, alt_pvalue=1e-6)[0]
    assert not independent_agreement(primary, same, alt_pvalue=0.5)[0]


def test_classify_sorts_every_reviewed_signal_into_one_table():
    review = pd.DataFrame(
        {
            "planet_id": ["ranked", "known", "blend", "reject"],
            "n_competing": [0, 0, 1, 0],
            "probability": [1.0, 1.0, 1.0, 1.0],
            "bad_oc": ["n", "n", "n", "n"],
        }
    )
    novelty = pd.DataFrame({"planet_id": ["known"], "previously_reported": [True]})
    out = classify(review, ranked_ids={"ranked"}, novelty=novelty)
    assert out.tolist() == [
        "ranked", "published_recovery", "ambiguous_association", "rejected_or_unresolved",
    ]


@pytest.fixture
def results(tmp_path, monkeypatch):
    for module in (step_timing, step_report):
        monkeypatch.setattr(module, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(step_report, "FIGURES", tmp_path / "figures")
    monkeypatch.setattr(step_report, "ROOT", tmp_path)
    monkeypatch.setattr(step_report, "DATA", tmp_path)
    return tmp_path


def _write_discovery(results):
    record, epochs = step_timing.process(signal_row(), [signal_row()], runs=results / "runs")
    pd.DataFrame([record]).to_csv(results / "discovery_timing.csv", index=False)
    epochs.to_csv(results / "discovery_epochs.csv", index=False)
    pd.DataFrame(
        [
            signal_row(
                aliases="TOI-1.01", gaia_dr3_id="123456789012", cluster="c", age_myr=50.0,
                age_source="x", probability=1.0, n_competing=0, n_memberships=1,
                bad_oc="n", age_conflict=False,
            )
        ]
    ).to_csv(results / "inventory_young.csv", index=False)
    pd.DataFrame(
        {
            "amplitude_min": [0.0] * 20, "status": "ok", "depth": 0.01,
            "planet_route_vetted": False, "visit_route": False,
        }
    ).to_csv(results / "injection_trials.csv", index=False)
    return record


@pytest.mark.integration
def test_report_ranks_only_after_both_manual_logs(fake_fetch, results):
    record = _write_discovery(results)
    assert record["planet_route_pass"] or record["visit_route_pass"]

    step_report.run()
    assert pd.read_csv(results / "candidates.csv").empty

    review = pd.read_csv(results / "review_table.csv")
    assert bool(review.independent_confirmation.iloc[0])
    assert review.n_controls.iloc[0] == 20

    pd.DataFrame(
        [{"planet_id": "TOI-1.01", "credible_transit": True, "vetting_ok": True, "notes": "ok"}]
    ).to_csv(results / "inspection_log.csv", index=False)
    pd.DataFrame(
        [{"planet_id": "TOI-1.01", "checked_date": "2026-12-03",
          "previously_reported": False, "references": "none", "notes": ""}]
    ).to_csv(results / "novelty_log.csv", index=False)
    review = review.assign(vetting_pass=True)  # isolate the gating logic
    ranked = step_report.shortlist(review)

    assert ranked.planet_id.tolist() == ["TOI-1.01"]
    assert ranked.tier.iloc[0] in (1, 2)
    assert ranked.next_window_utc.iloc[0]
    pd.DataFrame(
        [{"planet_id": "TOI-1.01", "centroid_offset_arcsec": 40.0, "secondary_sigma": 0.0}]
    ).to_csv(results / "blend_checks.csv", index=False)
    assert step_report.shortlist(review).empty


@pytest.mark.parametrize("step", cli.STEPS)
def test_cli_dispatches_each_step(step, tmp_path, monkeypatch):
    called = []
    names = (
        "step_sample", "observed_controls", "step_targets", "step_inventory", "step_recovery",
        "step_recovery_young", "step_timing", "step_injection", "step_report", "step_blends", "step_blind", "step_leads", "agol", "pilot",
    )
    for name in names:
        fake = types.ModuleType(f"ttvsurvey.{name}")
        entry = "main" if name == "observed_controls" else "run"
        setattr(fake, entry, lambda *a, _n=name, **kw: called.append(_n))
        monkeypatch.setitem(sys.modules, f"ttvsurvey.{name}", fake)
        monkeypatch.setattr(ttvsurvey, name, fake, raising=False)
    monkeypatch.setattr(cli, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(cli.os, "nice", lambda increment: 0)
    (tmp_path / "inventory_young.csv").write_text("tic_id,gaia_dr3_id\n1,2\n")

    cli.main([step])

    if step == "controls":
        assert called == ["observed_controls"]
    assert len(called) == (2 if step == "recovery" else 1)
