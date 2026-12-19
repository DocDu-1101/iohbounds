"""Hand-checkable cases and exhaustive checks for the assumption ladder.

The hand cases are small enough to verify on paper. The exhaustive checks compare the
level-2 envelope bounds with brute-force enumeration of every integer trajectory on small
synthetic problems, and check that the bounds widen as ``r`` grows and reach level 1.
"""
import itertools

import numpy as np
import pytest

from iohbounds import ladder as L

nan = np.nan


# --- hand cases -----------------------------------------------------------------------

def test_margin_law_gap_between_two_75s():
    v = np.array([75] + [nan] * 9 + [75], float)
    assert L.level2_bounds(v, 2)[:2] == (0, 0)  # 75 - 2*5 = 65: never below 65
    assert L.level2_bounds(v, 3)[:2] == (0, 3)  # middle three minutes can reach 60-63
    assert L.level1_bounds(v)[:2] == (0, 9)


def test_gap_from_low_to_normal():
    v = np.array([60, nan, nan, nan, nan, 70], float)
    assert L.level2_bounds(v, 5)[:2] == (1, 4)


def test_trailing_one_sided_gap():
    v = np.array([70, nan, nan, nan, nan, nan], float)
    assert L.level2_bounds(v, 2)[:2] == (0, 3)


def test_infeasible_endpoints_relax_rate_for_that_gap():
    v = np.array([90, nan, nan, 60], float)
    assert L.level2_bounds(v, 5) == (1, 1, 1)


def test_spec_style_carry_forward():
    v = np.array([60, nan, nan, nan, nan, nan, nan, 70], float)
    assert L.level1_bounds(v, carry=5) == (5, 7, 5)


def test_forced_low_minutes():
    v = np.array([60, nan, nan, 61], float)
    assert L.level2_bounds(v, 2)[:2] == (4, 4)


def test_empty_window_is_fully_unknown():
    v = np.full(10, nan)
    assert L.level1_bounds(v) == (0, 10, 0)
    assert L.level2_bounds(v, 2) == (0, 10, 0)
    with pytest.raises(ValueError):
        L.level3_prob(v, sigma=2.0, n_sim=10)


def test_nan_runs():
    v = np.array([nan, 1, nan, nan, 2, nan], float)
    assert list(L.nan_runs(v)) == [(0, 0), (2, 3), (5, 5)]
    assert list(L.nan_runs(np.array([1.0, 2.0]))) == []


@pytest.mark.parametrize("hmin,hmax,strict,want", [
    (16, 20, True, L.FLAGGED), (0, 15, True, L.NOT_FLAGGED), (10, 20, True, L.INDETERMINATE),
    (15, 20, False, L.FLAGGED), (0, 14, False, L.NOT_FLAGGED), (14, 15, False, L.INDETERMINATE),
])
def test_decide(hmin, hmax, strict, want):
    assert L.decide(hmin, hmax, strict=strict) == want


def test_decide_prob():
    assert L.decide_prob(0.96, 0.95) == L.FLAGGED
    assert L.decide_prob(0.04, 0.95) == L.NOT_FLAGGED
    assert L.decide_prob(0.50, 0.95) == L.INDETERMINATE


# --- level 3 --------------------------------------------------------------------------

def test_level3_fully_recorded_is_deterministic():
    v = np.r_[np.full(20, 60.0), np.full(10, 80.0)]
    assert L.level3_prob(v, sigma=2.0, n_sim=50, rng=np.random.default_rng(0)) == 1.0
    v = np.full(30, 80.0)
    assert L.level3_prob(v, sigma=2.0, n_sim=50, rng=np.random.default_rng(0)) == 0.0


def test_level3_stays_inside_level2_decisions():
    # a case that level 2 with a loose rate already decides must get probability 0 or 1
    v = np.array([90.0] + [nan] * 5 + [90.0] + [60.0] * 3)
    assert L.decide(*L.level2_bounds(v, 4)[:2], limit=3) == L.NOT_FLAGGED
    p = L.level3_prob(v, sigma=0.5, n_sim=200, limit=3, rng=np.random.default_rng(1))
    assert p == 0.0


def test_level3_probability_moves_with_sigma():
    v = np.array([66.0] + [nan] * 20 + [66.0])
    rng = np.random.default_rng(2)
    p_small = L.level3_prob(v, sigma=0.2, n_sim=2000, limit=5, rng=rng)
    p_large = L.level3_prob(v, sigma=3.0, n_sim=2000, limit=5, rng=rng)
    assert p_small < p_large


# --- exhaustive checks on small integer problems --------------------------------------

LO, HI, THETA = 58, 72, 65


def _brute_gap(a, b, n, r):
    best_min = best_max = None
    for path in itertools.product(range(LO, HI + 1), repeat=n):
        prev = a
        ok = True
        for x in path:
            if prev is not None and abs(x - prev) > r:
                ok = False
                break
            prev = x
        if not ok or (b is not None and abs(b - path[-1]) > r):
            continue
        c = sum(x < THETA for x in path)
        best_min = c if best_min is None else min(best_min, c)
        best_max = c if best_max is None else max(best_max, c)
    return best_min, best_max


def test_gap_envelopes_match_brute_force():
    rng = np.random.default_rng(1)
    checked = 0
    for _ in range(300):
        n = int(rng.integers(1, 5))
        r = int(rng.choice([1, 2, 3, 4]))
        kind = rng.choice(["both", "left", "right"])
        a = int(rng.integers(LO, HI + 1)) if kind in ("both", "left") else None
        b = int(rng.integers(LO, HI + 1)) if kind in ("both", "right") else None
        if a is not None and b is not None and abs(b - a) > r * (n + 1):
            continue
        Lw, Uw, _ = L.gap_envelopes(a, b, n, r, LO, HI)
        got = (int(np.sum(Uw < THETA)), int(np.sum(Lw < THETA)))
        assert got == _brute_gap(a, b, n, r), (a, b, n, r)
        checked += 1
    assert checked > 200


def test_level2_matches_brute_force_on_whole_cases():
    rng = np.random.default_rng(3)
    checked = 0
    for _ in range(1500):
        T = 7
        v = rng.integers(LO, HI + 1, size=T).astype(float)
        miss = rng.random(T) < 0.5
        miss[rng.integers(0, T)] = False
        v[miss] = nan
        r = int(rng.choice([1, 2, 3]))
        obs = np.flatnonzero(~np.isnan(v))
        if not all(abs(v[j] - v[i]) <= r * (j - i) for i, j in zip(obs[:-1], obs[1:])):
            continue
        unk = np.flatnonzero(np.isnan(v))
        if len(unk) > 4:  # keep the enumeration small (15**4 trajectories)
            continue
        paths = np.array(list(itertools.product(range(LO, HI + 1), repeat=len(unk))), float)
        x = np.repeat(v[None, :], len(paths), axis=0)
        x[:, unk] = paths
        ok = np.all(np.abs(np.diff(x, axis=1)) <= r, axis=1)
        c = np.sum(x[ok] < THETA, axis=1)
        cmin, cmax = int(c.min()), int(c.max())
        assert L.level2_bounds(v, r, THETA, LO, HI)[:2] == (cmin, cmax), (v, r)
        checked += 1
    assert checked > 100


def test_level2_widens_with_r_and_reaches_level1():
    rng = np.random.default_rng(4)
    for _ in range(200):
        T = int(rng.integers(20, 60))
        v = 70 + np.cumsum(rng.normal(0, 3, T))
        v[rng.random(T) < 0.6] = nan
        v[0] = 70
        prev = None
        for r in [0.5, 1, 2, 4, 8, 16, 1e6]:
            hmin, hmax, _ = L.level2_bounds(v, r)
            if prev is not None:
                assert hmin <= prev[0] and hmax >= prev[1]
            prev = (hmin, hmax)
        assert prev == L.level1_bounds(v)[:2]
