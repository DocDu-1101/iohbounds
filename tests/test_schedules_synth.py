import numpy as np
import pytest

from iohbounds import exposure, schedules as S, synth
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


def test_minutes_to_readings_round_trip_through_exposure():
    x = np.array([70.0] * 10 + [60.0] * 20 + [70.0] * 10)
    v = S.fixed_interval(x, 5)
    rd = synth.minutes_to_readings(v, t0=0.0, offset=0.0)
    assert len(rd) == 8
    ex = exposure(rd, 0.0, 40 * 60.0, Rule(source="case", carry_min=5))
    assert ex.U == pytest.approx(0.0)
    assert ex.H == pytest.approx(20.0)  # readings at 10, 15, 20, 25 min are low, each carried 5 min
