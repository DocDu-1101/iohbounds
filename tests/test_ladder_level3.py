"""Level 3 (probabilities under a bridge) and the AR(1) fit (synthetic data only)."""
import numpy as np
import pytest

from iohbounds import ladder as L


def ar1_traces(phi, s, n, T, mu, rng):
    out = []
    for _ in range(n):
        x = np.empty(T)
        x[0] = mu
        for t in range(1, T):
            x[t] = mu + phi * (x[t - 1] - mu) + rng.normal(0, s)
        out.append(x)
    return out


def test_fit_ar1_recovers_its_parameters():
    rng = np.random.default_rng(2)
    phi, s = L.fit_ar1(ar1_traces(0.8, 2.0, 40, 400, 80.0, rng))
    assert abs(phi - 0.8) < 0.03 and abs(s - 2.0) < 0.1
    with pytest.raises(ValueError):
        L.fit_ar1([np.full(10, 70.0)])


def test_ou_bridge_probabilities():
    rng = np.random.default_rng(4)
    full = np.full(30, 60.0)
    assert L.level3_prob_ou(full, 0.8, 2.0, rng=rng) == 1.0            # every minute recorded and low
    high = np.array([90.0] + [np.nan] * 28 + [90.0])
    assert L.level3_prob_ou(high, 0.8, 1.0, rng=rng) == 0.0            # far from 65: gaps are skipped
    low_gap = np.array([60.0] + [np.nan] * 28 + [60.0])
    p_low = L.level3_prob_ou(low_gap, 0.9, 1.0, mu=60.0, n_sim=400, rng=rng)
    p_mid = L.level3_prob_ou(low_gap, 0.9, 1.0, mu=70.0, n_sim=400, rng=rng)
    assert p_low > 0.95 and p_mid < p_low
    edge = np.array([np.nan] * 20 + [60.0] * 10)                      # one-sided gap at the start
    assert 0.0 <= L.level3_prob_ou(edge, 0.8, 2.0, n_sim=200, rng=rng, strict=False) <= 1.0
    lo, hi = L.level2_bounds(low_gap, 0.5)[:2]
    if L.decide(lo, hi) != 0:                                          # level 3 inside level 2 decisions
        assert L.level3_prob_ou(low_gap, 0.9, 0.3, mu=60.0, n_sim=200, rng=rng) in (0.0, 1.0)
    with pytest.raises(ValueError):
        L.level3_prob_ou(full, 1.0, 2.0)
    with pytest.raises(ValueError):
        L.level3_prob_ou(np.full(5, np.nan), 0.5, 2.0)


def test_random_walk_level3_edges():
    rng = np.random.default_rng(6)
    trailing = np.array([60.0] * 10 + [np.nan] * 20)
    leading = trailing[::-1].copy()
    p1 = L.level3_prob(trailing, 1.0, n_sim=500, rng=rng)
    p2 = L.level3_prob(leading, 1.0, n_sim=500, rng=np.random.default_rng(6))
    assert 0.0 < p1 < 1.0 and abs(p1 - p2) < 0.1
    with pytest.raises(ValueError):
        L.level3_prob(np.full(5, np.nan), 1.0)
