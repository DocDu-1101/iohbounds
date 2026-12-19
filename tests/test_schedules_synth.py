import numpy as np
import pytest

from iohbounds import exposure, ladder as L, schedules as S, synth
from iohbounds.coverage import Rule

nan = np.nan


def test_synthetic_case_is_reproducible_and_in_range():
    a = synth.synthetic_case(np.random.default_rng(42))
    b = synth.synthetic_case(np.random.default_rng(42))
    assert np.array_equal(a, b)
    assert 90 <= a.size <= 360
    assert a.min() >= 30 and a.max() <= 160
    for name, kw in synth.SCENARIOS.items():
        x = synth.synthetic_case(np.random.default_rng(1), T=200, **kw)
        assert x.shape == (200,), name


def test_scenarios_differ_in_the_expected_direction():
    rng = np.random.default_rng(5)
    base = np.mean([synth.synthetic_case(rng, T=200).mean() for _ in range(200)])
    low = np.mean([synth.synthetic_case(rng, T=200, **synth.SCENARIOS["low_baseline"]).mean()
                   for _ in range(200)])
    assert low < base


def test_fixed_interval_and_mask():
    x = np.arange(60.0, 72.0)
    v = S.fixed_interval(x, 5, start=2)
    assert list(np.flatnonzero(~np.isnan(v))) == [2, 7]
    assert np.array_equal(v[[2, 7]], x[[2, 7]])
    with pytest.raises(ValueError):
        S.fixed_interval(x, 0)
    x2 = x.copy()
    x2[7] = nan  # a kept minute without a trace value gives no reading
    assert list(np.flatnonzero(~np.isnan(S.fixed_interval(x2, 5, 2)))) == [2]


def test_random_start_and_intervals():
    rng = np.random.default_rng(0)
    starts = {S.random_start(5, rng) for _ in range(200)}
    assert starts == {0, 1, 2, 3, 4}
    x = synth.synthetic_case(np.random.default_rng(3), T=300)
    v = S.random_intervals(x, np.random.default_rng(3), intervals=((3,), (1.0,)))
    assert np.array_equal(np.flatnonzero(~np.isnan(v)), np.arange(0, 300, 3))
    v = S.random_intervals(x, np.random.default_rng(3))
    assert 5 < S.readings_per_hour(v) < 30


def test_donor_pattern():
    x = np.arange(60.0, 70.0)
    v = S.donor_pattern(x, [0, 3, 6, 12], shift=1)
    assert list(np.flatnonzero(~np.isnan(v))) == [2, 5]


def test_margin_schedule_keeps_count_exact_under_its_rate():
    """Under the margin rule, level 2 at r = r_p decides every case exactly (no
    possibly-low unrecorded minute) when the trace obeys the rate bound."""
    rng = np.random.default_rng(11)
    r_p = 3.0
    for _ in range(100):
        steps = rng.uniform(-r_p, r_p, 150)
        x = np.round(np.clip(72 + np.cumsum(steps), 40, 110))
        # rounding can create steps up to r_p + 1; use the integer rate bound accordingly
        v = S.margin_schedule(x, r_p + 1)
        hmin, hmax = L.level2_bounds(v, r_p + 1)[:2]
        true_low = int(np.sum(x < L.THETA))
        assert hmin <= true_low <= hmax
        assert hmax - hmin <= int(np.sum(np.isnan(v[-5:])))  # only the tail can stay open


def test_margin_schedule_rules():
    x = np.full(40, 80.0)
    v = S.margin_schedule(x, 3.0)  # (80 - 65) / 3 = 5 -> next after 6, clipped to 5
    assert list(np.flatnonzero(~np.isnan(v))) == list(range(0, 40, 5))
    x = np.full(40, 60.0)
    assert np.all(~np.isnan(S.margin_schedule(x, 3.0)))  # below theta: every minute
    v = S.margin_schedule(x, 3.0, slack=True)  # flagged after 16 low readings -> every 5 min
    kept = np.flatnonzero(~np.isnan(v))
    assert list(kept[:16]) == list(range(16)) and np.all(np.diff(kept[15:]) == 5)
    with pytest.raises(ValueError):
        S.margin_schedule(x, 0)
    with pytest.raises(ValueError):
        S.margin_schedule(x, 3.0, noise=2.0)
    v = S.margin_schedule(np.full(30, 80.0), 3.0, noise=2.0, rng=np.random.default_rng(0))
    assert np.all(v[~np.isnan(v)] == np.round(v[~np.isnan(v)]))


def test_minutes_to_readings_round_trip_through_exposure():
    x = np.array([70.0] * 10 + [60.0] * 20 + [70.0] * 10)
    v = S.fixed_interval(x, 5)
    rd = synth.minutes_to_readings(v, t0=0.0, offset=0.0)
    assert len(rd) == 8
    ex = exposure(rd, 0.0, 40 * 60.0, Rule(source="case", carry_min=5))
    assert ex.U == pytest.approx(0.0)
    assert ex.H == pytest.approx(20.0)  # readings at 10, 15, 20, 25 min are low, each carried 5 min
