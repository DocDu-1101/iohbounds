"""Window medians (lower time resolution for the arterial series), on small synthetic cases."""
import numpy as np
import pytest

from iohbounds import Rule, coverage, exposure, make_readings
from iohbounds.coverage import window_medians

M = 60.0
D3 = Rule(source="max", carry_min=5, median_min=5)


def art_every_minute(values, start=0):
    return make_readings([(start + i) * M for i in range(len(values))], values, source="art")


def test_phase_changes_edge_windows():
    r = art_every_minute([75] * 30)
    U = [exposure(r, 0, 30 * M, Rule(source="max", carry_min=5, median_min=5, median_phase_min=ph)).U
         for ph in range(5)]
    # a first window shorter than 4 minutes, or a last one, is not valid and stays uncovered
    assert U == [0.0, 1.0, 5.0, 5.0, 1.0]


def test_window_needs_four_observed_minutes():
    t = np.array([0, 60, 120, 180]) * 1.0  # readings cover 0-5 min for 4 x 1 min... last carried 2 min
    t0, t1, m = window_medians(t, [70, 70, 70, 70], 0, 300)
    assert list(zip(t0, t1, m)) == [(0.0, 300.0, 70.0)]  # 60+60+60+120 = 300 s observed
    t0, _, _ = window_medians(np.array([0.0, 60.0]), [70, 70], 0, 300)
    assert t0.size == 0  # 60 + 120 = 180 s < 240 s


def test_median_is_not_carried_forward():
    r = art_every_minute([60] * 5)  # one valid window 0-5 min
    e = exposure(r, 0, 20 * M, D3)
    assert (e.H, e.U) == (5.0, 15.0)


def test_cuff_carry_stops_at_median_window():
    rd = make_readings([0, 5 * M, 6 * M, 7 * M, 8 * M, 9 * M], [60, 80, 80, 80, 80, 80],
                       source=["cuff", "art", "art", "art", "art", "art"])
    seg = coverage(rd, 0, 10 * M, D3)
    # cuff 60 counts 0-5 min (would be carried 5 min anyway); the median window starts at 5
    assert seg.covered_seconds() == 600.0
    assert np.all(seg.v[seg.a < 300] == 60) and np.all(seg.v[seg.a >= 300] == 80)
    rd2 = make_readings([0, 3 * M, 5 * M, 6 * M, 7 * M, 8 * M, 9 * M], [60, 62, 80, 80, 80, 80, 80],
                        source=["cuff", "cuff", "art", "art", "art", "art", "art"])
    e = exposure(rd2, 0, 10 * M, D3)
    assert (e.H, e.U) == (5.0, 0.0)  # 62 at 3 min stops at 5 min, not 8 min


def test_cuff_value_that_loses_its_minute_is_not_carried():
    # median 80 covers 0-5; cuff 70 at minute 1 loses that minute to the higher median
    rd = make_readings([0, M, 2 * M, 3 * M, 4 * M, M], [80, 80, 80, 80, 80, 70],
                       source=["art"] * 5 + ["cuff"])
    e = exposure(rd, 0, 10 * M, D3)
    assert e.U == pytest.approx(5.0)
    # a cuff value higher than the median wins its minute and is carried until the next value
    rd = make_readings([0, 60, 120, 180, 240, 240], [70, 70, 70, 70, 70, 90],
                       source=["art"] * 5 + ["cuff"])
    seg = coverage(rd, 0, 15 * M, D3)
    assert (240.0, 300.0, 90.0) in list(zip(seg.a, seg.b, seg.v))
    assert seg.b.max() == pytest.approx(540.0)  # 90 carried 5 min from minute 4


def test_case_rule_with_medians_uses_arterial_only():
    rd = make_readings([i * M for i in range(10)] + [12 * M], [70] * 10 + [50],
                       source=["art"] * 10 + ["cuff"])
    e = exposure(rd, 0, 15 * M, Rule(source="case", carry_min=15, median_min=5))
    assert (e.H, e.U) == (0.0, 5.0)  # arterial case: the cuff reading is not used


def test_median_rule_validation():
    with pytest.raises(ValueError):
        Rule(source="time", median_min=5)
    with pytest.raises(ValueError):
        Rule(source="max", order="separate", median_min=5)
    with pytest.raises(ValueError):
        Rule(median_min=0)
