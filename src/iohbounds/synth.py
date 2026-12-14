"""Synthetic intraoperative MAP traces for examples, tests and simulation studies.

The generator is a hand-built model, not fitted to any patient data: a baseline level, a
post-induction dip, a few hypotensive episodes (Poisson in time, each with a fall, a plateau
and a recovery) and AR(1) noise, rounded to whole mmHg. It is meant to produce traces with
realistic *shape* (episodes of a few to tens of minutes, gaps that matter) so that methods
can be studied where the full trace is known.
"""
from __future__ import annotations

import numpy as np

from .readings import make_readings

#: Parameter sets for :func:`synthetic_case` used in the examples.
SCENARIOS = {
    "base": {},
    "volatile": {"sig_range": (2.0, 4.0), "abrupt": 0.4},
    "low_baseline": {"mu_mean": 76},
}


def synthetic_case(rng, mu_mean=84.0, sig_range=(1.0, 2.6), abrupt=0.15, ep_rate=1 / 110,
                   T=None, lo=30, hi=160):
    """One synthetic minute-by-minute MAP trace (mmHg).

    ``rng`` is a :class:`numpy.random.Generator`. ``T`` is the length in minutes (default:
    uniform on 90..360). ``mu_mean`` is the mean baseline, ``sig_range`` the range of the AR(1)
    noise SD, ``abrupt`` the share of episodes with a one-minute fall, ``ep_rate`` episodes per
    minute.

    >>> import numpy as np
    >>> x = synthetic_case(np.random.default_rng(1), T=120)
    >>> x.shape, bool(np.all(x == np.round(x)))
    ((120,), True)
    """
    T = int(rng.integers(90, 361)) if T is None else int(T)
    mu0 = float(np.clip(rng.normal(mu_mean, 9), 66, 115))
    t = np.arange(T, dtype=float)
    m = np.full(T, mu0)
    ti, depth, down, up = rng.uniform(2, 12), rng.gamma(3, 5.5), rng.uniform(2, 8), rng.uniform(8, 25)
    m -= np.where(t < ti, 0, np.where(t < ti + down, depth * (t - ti) / down,
                  np.where(t < ti + down + up, depth * (1 - (t - ti - down) / up), 0)))
    for _ in range(rng.poisson(T * ep_rate)):
        on, dd = rng.uniform(15, max(16, T - 5)), rng.uniform(6, 26)
        rd = 1.0 if rng.random() < abrupt else rng.uniform(1, 5)
        pl, ru = rng.uniform(0, 14), rng.uniform(1, 4)
        m -= np.where(t < on, 0, np.where(t < on + rd, dd * (t - on) / rd,
                      np.where(t < on + rd + pl, dd,
                      np.where(t < on + rd + pl + ru, dd * (1 - (t - on - rd - pl) / ru), 0))))
    sig = rng.uniform(*sig_range)
    y = np.zeros(T)
    e = rng.normal(size=T)
    for i in range(1, T):
        y[i] = 0.85 * y[i - 1] + sig * e[i]
    return np.clip(np.round(m + y), lo, hi)


def minutes_to_readings(v, t0=0.0, source="cuff", offset=0.0):
    """Turn a minute vector into :class:`~iohbounds.readings.Readings` at ``t0 + 60 * minute + offset``
    seconds, dropping ``nan`` minutes, so that simulated records can go through the
    computation rules of :mod:`iohbounds.coverage` and :mod:`iohbounds.exposure`."""
    v = np.asarray(v, float)
    m = np.flatnonzero(~np.isnan(v))
    return make_readings(t0 + 60.0 * m + offset, v[m], source=source)


__all__ = ["SCENARIOS", "synthetic_case", "minutes_to_readings"]
