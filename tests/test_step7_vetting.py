"""Step 7: automated checks on a timing signal."""

import numpy as np
from quicklook.ttv import TransitTime

from ttvsurvey.vetting import drop_tests, duration_pinned, event_flags, split_visit_ids


def _times(offsets, gap_at=None):
    out = []
    for i, off in enumerate(offsets):
        epoch = i + (50 if gap_at is not None and i >= gap_at else 0)
        out.append(TransitTime(epoch, 10.0 * epoch + off, 0.001, 0.1, 0.01, 20.0))
    return tuple(out)


def test_split_visit_ids_starts_a_new_visit_after_a_long_gap():
    assert split_visit_ids([0.0, 10.0, 200.0, 210.0], gap=30.0).tolist() == [0, 0, 1, 1]


def test_drop_tests_signal_from_one_epoch_does_not_survive():
    out = drop_tests(_times([0, 0, 0.05, 0, 0, 0]))
    assert out["survives_drop_epoch"] is False


def test_drop_tests_alternating_signal_survives():
    out = drop_tests(_times([0.02, -0.02, 0.02, -0.02, 0.02, -0.02, 0.02]))
    assert out["survives_drop_epoch"] is True


def test_event_flags_marks_partial_transit_and_gap_edge():
    cadence = 2 / 1440
    time = np.arange(0.0, 20.0, cadence)
    time = time[~((time > 10.0) & (time < 10.5))]
    flags = event_flags(time, tc=10.0, duration=0.2, momentum_dumps=[])
    assert "partial" in flags
    assert "gap_edge" in flags
    assert event_flags(time, tc=5.0, duration=0.2, momentum_dumps=[]) == []
    assert "momentum_dump" in event_flags(time, 5.0, 0.2, momentum_dumps=[5.05])


def test_duration_pinned_detects_fits_stuck_at_the_allowed_bounds():
    assert duration_pinned([0.25, 0.1, 0.05], reference=0.1).tolist() == [True, False, True]


def test_two_adjacent_positive_excursions_flag_possible_flare():
    from types import SimpleNamespace
    from ttvsurvey.vetting import transit_activity_flags
    rng = np.random.default_rng(91)
    t = np.arange(-0.3, 0.3, 1/720)
    f = 1 + rng.normal(0, 0.0002, t.size)
    f[np.abs(t)<0.04] -= 0.01
    transit = SimpleNamespace(tc=0, epoch=2, duration=0.09)
    assert "possible_flare" not in transit_activity_flags(t, f, [transit])[0]
    f[(t>0.08) & (t<0.09)] += 0.025
    assert "possible_flare" in transit_activity_flags(t, f, [transit])[0]
