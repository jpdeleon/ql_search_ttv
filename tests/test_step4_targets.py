"""Step 4: age and probability cuts, release check and audit."""

import pandas as pd
import pytest

from ttvsurvey import step_targets
from ttvsurvey.clusters import apply_cuts, combine_ages, normalize_name
from ttvsurvey.provenance import md5_file

GAIA = 6959000000000000001


def _release(tmp_path, monkeypatch):
    """A two-star UCC release plus a second age source."""
    ucc = tmp_path / "ucc"
    ucc.mkdir()
    pd.DataFrame(
        {"name": ["young"], "Age_[Myr]": [50.0], "Age_STDDEV": [5.0], "bad_oc": ["n"]}
    ).to_csv(ucc / "UCC_cat.csv", index=False)
    pd.DataFrame(
        {"name": ["young", "young"], "Source": [GAIA, GAIA + 1], "probs": [0.99, 0.1],
         "RA_ICRS": [10.0, 20.0], "DE_ICRS": [0.0, 0.0], "pmRA": 0.0, "pmDE": 0.0}
    ).to_parquet(ucc / "UCC_members.parquet")
    (tmp_path / "He2022b").mkdir()
    (tmp_path / "He2022b" / "He2022b_tab0.txt").write_text("Cluster logAge\nyoung 7.7\n")
    names = ("UCC_cat.csv", "UCC_members.parquet")
    for name, value in {
        "RESULTS_DIR": tmp_path, "ROOT": tmp_path, "UCC_DIR": ucc, "GALLERY_DIR": tmp_path,
        "UCC_CHECKSUMS": {n: md5_file(ucc / n) for n in names},
    }.items():
        monkeypatch.setattr(step_targets, name, value)


def _members():
    return pd.DataFrame(
        {
            "gaia_dr3_id": ["1", "2", "3", "4", "5", "5"],
            "cluster": ["a", "a", "old", "noage", "a", "young"],
            "probability": [0.9, 0.5, 0.9, 0.9, 0.8, 0.95],
        }
    )


def _ages():
    return pd.DataFrame(
        {
            "cluster": ["a", "old", "young"],
            "age_myr": [500.0, 3000.0, 40.0],
            "age_conflict": [False, False, False],
        }
    )


def test_normalize_name_ignores_case_spaces_and_underscores():
    assert normalize_name("Melotte_22") == normalize_name("melotte 22") == "melotte22"


def test_apply_cuts_keeps_young_probable_members_and_audits_the_rest():
    selected, audit = apply_cuts(_members(), _ages())
    assert sorted(set(selected.gaia_dr3_id)) == ["1", "5"]
    reasons = dict(zip(audit.gaia_dr3_id, audit.reason))
    assert reasons["2"] == "low_probability"
    assert reasons["3"] == "too_old"
    assert reasons["4"] == "no_age"


def test_apply_cuts_keeps_every_proposed_membership_and_flags_young_subset():
    selected, _ = apply_cuts(_members(), _ages())
    star = selected[selected.gaia_dr3_id == "5"]
    assert len(star) == 2
    assert star.n_memberships.tolist() == [2, 2]
    assert dict(zip(star.cluster, star.below_100myr)) == {"a": False, "young": True}


def test_combine_ages_records_conflicting_estimates():
    estimates = pd.DataFrame(
        {
            "cluster": ["a", "a", "b"],
            "age_myr": [100.0, 2000.0, 50.0],
            "source": ["x", "y", "x"],
        }
    )
    ages = combine_ages(estimates, priority=("x", "y")).set_index("cluster")
    assert ages.loc["a", "age_myr"] == 100.0
    assert bool(ages.loc["a", "age_conflict"]) is True
    assert ages.loc["a", "age_all"] == "x:100;y:2000"
    assert bool(ages.loc["b", "age_conflict"]) is False


def test_targets_selects_young_probable_members_and_audits_the_rest(tmp_path, monkeypatch):
    _release(tmp_path, monkeypatch)

    summary = step_targets.targets()

    assert summary["selected_stars"] == 1
    assert summary["audit_reasons"] == {"low_probability": 1}


def test_targets_refuses_a_different_release(tmp_path, monkeypatch):
    _release(tmp_path, monkeypatch)
    monkeypatch.setattr(step_targets, "UCC_CHECKSUMS", {"UCC_cat.csv": "0" * 32})

    with pytest.raises(ValueError, match="does not match release"):
        step_targets.targets()
