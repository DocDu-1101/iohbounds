"""Further checks of readings, rules and exposure measures (hand-worked)."""
import numpy as np
import pytest

from iohbounds import RESEARCH_15, Rule, coverage, exposure, make_readings, map_from_pressures, minute_grid
from iohbounds.coverage import carry_segments, max_overlay, Segments

M = 60.0


def test_artifacts_are_dropped():
    r = make_readings([0, M, 2 * M], [15, 60, 250])
    e = exposure(r, 0, 3 * M)
    assert (e.H, e.U) == (2, 1)  # only 60 at minute 1 is used; it covers 1-3


def test_direct_map_preferred_at_the_same_time():
    r = make_readings([0, 0, 0], [50, 50, 80], direct=[False, False, True])
    assert exposure(r, 0, 5 * M).H == 0


def test_median_of_readings_at_the_same_time():
    r = make_readings([0, 0, 0], [60, 62, 90])
    e = exposure(r, 0, 4 * M)
    assert e.H == 4 and e.min_value == 62


def test_case_rule_uses_cuff_below_ten_arterial_readings():
    t = [i * M for i in range(9)] + [0.0]
    r = make_readings(t, [50] * 9 + [80], source=["art"] * 9 + ["cuff"])
    e = exposure(r, 0, 10 * M, RESEARCH_15)
    assert e.H == 0 and e.U == 0  # cuff 80 at 0 covers 10 minutes; arterial readings ignored


def test_time_rule_prefers_arterial_where_present():
    r = make_readings([0, 0, 5 * M], [80, 60, 60], source=["art", "cuff", "cuff"])
    e = exposure(r, 0, 10 * M, Rule(source="time", carry_min=15))
    assert e.H == 5  # art 80 covers 0-5, cuff 60 covers 5-10


def test_area_twa_and_episodes():
    r = make_readings([0, 2 * M, 4 * M, 6 * M], [60, 70, 55, 80])
    e = exposure(r, 0, 8 * M)
    assert e.area_below == pytest.approx(5 * 2 + 10 * 2)
    assert e.twa == pytest.approx(30 / 8)
    assert e.n_episodes == 2 and e.longest_episode == 2
    assert e.minutes_below2 == 0  # 55 is not below 55


def test_episode_spans_two_readings():
    r = make_readings([0, 2 * M, 4 * M], [60, 50, 80])
    e = exposure(r, 0, 6 * M)
    assert e.n_episodes == 1 and e.longest_episode == 4


def test_map_from_pressures():
    assert map_from_pressures(120, 60) == pytest.approx(80)
    assert np.isnan(map_from_pressures(60, 60))


def test_empty_window():
    e = exposure(make_readings([100 * M], [60]), 0, 10 * M)
    assert (e.H, e.U, e.classify()) == (0, 10, "not flagged")


def test_carry_segments_and_overlay():
    s = carry_segments([0, 120], [80, 60], 0, 600, 300)
    assert s.a.tolist() == [0, 120] and s.b.tolist() == [120, 420]
    o = max_overlay([Segments(np.array([0.0]), np.array([300.0]), np.array([80.0])),
                     Segments(np.array([120.0]), np.array([420.0]), np.array([60.0]))])
    assert o.a.tolist() == [0, 300] and o.b.tolist() == [300, 420] and o.v.tolist() == [80, 60]


def test_floor_minute():
    r = make_readings([30, 90], [60, 70])
    s = coverage(r, 0, 300, Rule(source="max", carry_min=5, floor_minute=True))
    assert s.a.tolist() == [0, 60]


def test_minute_grid():
    g = minute_grid(make_readings([0, 30, 150, 240], [70, 72, 60, 50]), 0, 240)
    assert np.allclose(g, [71, np.nan, 60, np.nan], equal_nan=True)
    with pytest.raises(ValueError):
        minute_grid(make_readings([0], [70]), 10, 10)


def test_bad_inputs():
    with pytest.raises(ValueError):
        make_readings([0, 1], [70])
    with pytest.raises(ValueError):
        make_readings([0], [70], source="line")
    with pytest.raises(ValueError):
        Rule(source="case", order="separate")
