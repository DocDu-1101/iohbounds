"""Exact whole-record bounds checked against brute force on small synthetic integer records."""
import itertools

import numpy as np
import pytest

from iohbounds import exact as E
from iohbounds import ladder as L

nan = np.nan
THETA, LO, HI = 65.0, 56.0, 74.0


def below(x):
    return np.asarray(x) < THETA


def outside(x):
    x = np.asarray(x)
    return (x < THETA) | (x > 70)


def brute(v, r, d, f):
    """Exhaustive (min, max) of sum f(x) over integer trajectories; None if none is feasible."""
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    choices = [range(int(max(LO, np.ceil(v[t] - d))), int(min(HI, np.floor(v[t] + d))) + 1)
               if obs[t] else range(int(LO), int(HI) + 1) for t in range(v.size)]
    lo = hi = None
    for path in itertools.product(*choices):
        x = np.array(path, float)
        steps = np.abs(np.diff(x))
        constrained = ~(obs[1:] & obs[:-1])
        if np.any(steps[constrained] > r):
            continue
        c = int(np.sum(f(x)))
        lo = c if lo is None else min(lo, c)
        hi = c if hi is None else max(hi, c)
    return None if lo is None else (lo, hi)


def needs_relax(v, r):
    T = len(v)
    return any(abs(v[s - 1] - v[e + 1]) > r * (e - s + 2)
               for s, e in L.nan_runs(v) if s > 0 and e < T - 1)


def random_records(seed, n, max_unknown=3):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        T = int(rng.integers(3, 7))
        v = rng.integers(58, 73, T).astype(float)
        v[rng.random(T) < 0.5] = nan
        if np.isnan(v).all() or np.isnan(v).sum() > max_unknown:
            continue
        out.append((v, int(rng.integers(1, 4)), int(rng.integers(0, 2))))
    return out


def test_dp_matches_brute_force_both_indicators():
    for v, r, _ in random_records(1, 120):
        for f in (below, outside):
            assert E.dp_bounds(v, r, f=f, lo=LO, hi=HI) == brute(v, r, 0, f), (v, r, f.__name__)


def test_dp_with_tolerance_matches_brute_force():
    for v, r, d in random_records(2, 80, max_unknown=2):
        assert E.dp_bounds(v, r, delta=d, lo=LO, hi=HI) == brute(v, r, d, below), (v, r, d)


def test_dp_equals_level2_for_one_sided_indicator():
    rng = np.random.default_rng(3)
    checked = 0
    for _ in range(200):
        T = int(rng.integers(10, 40))
        v = 70 + np.round(np.cumsum(rng.normal(0, 2, T)))
        v[rng.random(T) < 0.6] = nan
        r = int(rng.integers(1, 5))
        if np.isnan(v).all() or needs_relax(v, r):
            continue
        assert E.dp_bounds(v, r) == L.level2_bounds(v, r)[:2]
        checked += 1
    assert checked > 50


def test_interval_bounds_contain_dp_and_equal_it_one_sided():
    looser = 0
    for v, r, _ in random_records(4, 150):
        if needs_relax(v, r):
            continue
        dp_b = E.dp_bounds(v, r, f=below, lo=LO, hi=HI)
        assert E.interval_bounds(v, r, f=below, lo=LO, hi=HI) == dp_b
        dp_o = E.dp_bounds(v, r, f=outside, lo=LO, hi=HI)
        iv_o = E.interval_bounds(v, r, f=outside, lo=LO, hi=HI)
        assert iv_o[0] <= dp_o[0] and iv_o[1] >= dp_o[1]
        looser += iv_o != dp_o
    assert looser > 0  # the two-sided interval method is sometimes wider


def test_two_sided_interval_can_be_loose():
    # 61, two unknown minutes, 70, r = 5, target range [65, 70]: minute 1 can be below 65
    # (needs x1 <= 64) and minute 2 above 70 (needs x2 = 71, so x1 >= 66), but not both.
    v = np.array([61.0, nan, nan, 70.0])
    assert E.dp_bounds(v, 5, f=outside, lo=LO, hi=HI) == (1, 2)
    assert E.interval_bounds(v, 5, f=outside, lo=LO, hi=HI) == (1, 3)


def test_dp_infeasible_returns_none_and_bad_r():
    assert E.dp_bounds(np.array([60.0, nan, 74.0]), 1, lo=LO, hi=HI) is None
    with pytest.raises(ValueError):
        E.dp_bounds(np.array([60.0, nan, 61.0]), 1.5)


def test_twopass_matches_brute_force_when_feasible():
    n_feasible = 0
    for v, r, d in random_records(5, 150, max_unknown=2):
        bf = brute(v, r, d, below)
        hmin, hmax, ok = E.twopass_bounds(v, r, d, theta=THETA, lo=LO, hi=HI)
        if bf is None:
            assert not ok
            continue
        assert ok and (hmin, hmax) == bf, (v, r, d)
        n_feasible += 1
    assert n_feasible > 80


def test_twopass_equals_per_gap_delta_without_relaxation():
    for v, r, d in random_records(6, 150):
        if needs_relax(v, r):
            continue
        hmin, hmax, ok = E.twopass_bounds(v, r, d, theta=THETA, lo=LO, hi=HI)
        if ok:
            assert (hmin, hmax) == L.level2_bounds_delta(v, r, d, theta=THETA, lo=LO, hi=HI)


def test_level2_delta_zero_equals_level2():
    rng = np.random.default_rng(7)
    for _ in range(100):
        T = int(rng.integers(5, 40))
        v = 70 + np.cumsum(rng.normal(0, 3, T))
        v[rng.random(T) < 0.5] = nan
        r = float(rng.choice([1, 2.5, 4]))
        assert L.level2_bounds_delta(v, r, 0.0) == L.level2_bounds(v, r)[:2]


def test_hybrid_is_feasible_and_monotone():
    rng = np.random.default_rng(8)
    path = [(1, 0), (2, 0), (2, 2), (4, 2), (4, 4), (8, 8)]
    for _ in range(100):
        T = int(rng.integers(10, 50))
        v = 70 + np.round(np.cumsum(rng.normal(0, 4, T)))
        v[rng.random(T) < 0.6] = nan
        prev = None
        for r, d in path:
            hmin, hmax = E.hybrid_bounds(v, r, d)
            if prev is not None:
                assert hmin <= prev[0] and hmax >= prev[1]
            prev = (hmin, hmax)


def test_hybrid_equals_twopass_when_no_relaxation():
    for v, r, d in random_records(9, 100):
        if needs_relax(v, r):
            continue
        hmin, hmax, ok = E.twopass_bounds(v, r, d, theta=THETA, lo=LO, hi=HI)
        if ok:
            assert E.hybrid_bounds(v, r, d, theta=THETA, lo=LO, hi=HI) == (hmin, hmax)
