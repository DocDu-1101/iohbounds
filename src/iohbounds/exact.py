"""Exact bounds for the whole record, for any per-minute indicator.

:func:`iohbounds.ladder.level2_bounds` works gap by gap and is exact for the one-sided
indicator "MAP below theta". The functions here cover the general case:

* :func:`dp_bounds` - exact range of ``sum_t f(x_t)`` for any per-minute indicator ``f``
  (for example time *outside* a target range), by dynamic programming over a value grid.
* :func:`interval_bounds` - the cheaper per-minute interval propagation through the gap
  envelopes. Always valid (it contains the exact range); exact for a monotone indicator,
  possibly wider for a two-sided one.
* :func:`twopass_envelopes` / :func:`twopass_bounds` - least and greatest feasible value of
  every minute under a rate bound ``r`` and a measurement tolerance ``delta`` (each reading
  is only known to within ``+/- delta``), by one forward and one backward pass. For the
  one-sided indicator the counts are exact whenever the constraints are feasible.
* :func:`hybrid_bounds` - as :func:`twopass_bounds`, but a gap whose readings need a faster
  change than ``r`` gets its own, larger rate first, so the constraints are never
  infeasible and the bounds widen monotonically as ``r`` and ``delta`` grow.

All constraints follow the ladder's level 2: the rate bound applies to every step that
touches an unrecorded minute; two adjacent recorded minutes are not constrained.
"""
from __future__ import annotations

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .ladder import HI, LO, THETA, gap_envelopes, nan_runs

_INF = 10**9


def _window(arr, h, fill, reducer):
    if h == 0:
        return arr.copy()
    pad = np.full(h, fill, dtype=arr.dtype)
    return reducer(sliding_window_view(np.concatenate([pad, arr, pad]), 2 * h + 1), axis=1)


def _below(theta):
    return lambda x: np.asarray(x) < theta


def dp_bounds(v, r, f=None, theta=THETA, delta=0.0, lo=LO, hi=HI, step=1.0):
    """Exact ``(min, max)`` of ``sum_t f(x_t)`` over trajectories allowed by the record.

    ``f`` maps an array of values to 0/1 (or small integers); default "below ``theta``".
    Values run over the grid ``lo, lo + step, ..., hi``; ``r`` must be a multiple of
    ``step``. With integer readings, integer ``r`` and ``delta`` and ``step = 1`` the grid
    result equals the continuous one for a threshold indicator. A recorded minute may take
    any grid value within ``delta`` of its reading. Returns ``None`` when no trajectory
    satisfies the constraints (the per-gap methods relax ``r`` instead).

    >>> import numpy as np
    >>> v = np.array([75.0] + [np.nan] * 9 + [75.0])
    >>> dp_bounds(v, 3)
    (0, 3)
    >>> outside = lambda x: (np.asarray(x) < 65) | (np.asarray(x) > 100)
    >>> dp_bounds(np.array([99.0, np.nan, np.nan, 99.0]), 2, f=outside)
    (0, 2)
    """
    v = np.asarray(v, float)
    if v.size == 0:
        return 0, 0
    f = _below(theta) if f is None else f
    h = r / step
    if abs(h - round(h)) > 1e-9:
        raise ValueError("r must be a multiple of step")
    h = int(round(h))
    grid = np.arange(lo, hi + step / 2, step, dtype=float)
    fv = np.asarray(f(grid)).astype(np.int64)
    obs = ~np.isnan(v)

    def allowed(t):
        if obs[t]:
            return (grid >= v[t] - delta - 1e-9) & (grid <= v[t] + delta + 1e-9)
        return np.ones(grid.size, bool)

    a0 = allowed(0)
    mn = np.where(a0, fv, _INF)
    mx = np.where(a0, fv, -_INF)
    for t in range(1, v.size):
        if (not obs[t]) or (not obs[t - 1]):
            pm = _window(mn, h, _INF, np.min)
            px = _window(mx, h, -_INF, np.max)
        else:
            pm = np.full(grid.size, mn.min())
            px = np.full(grid.size, mx.max())
        al = allowed(t)
        mn = np.where(al & (pm < _INF), pm + fv, _INF)
        mx = np.where(al & (px > -_INF), px + fv, -_INF)
    if mn.min() >= _INF:
        return None
    return int(mn.min()), int(mx.max())


def interval_bounds(v, r, f=None, theta=THETA, lo=LO, hi=HI):
    """Per-minute interval propagation: a gap minute counts as certainly ``f = 1`` if ``f`` is 1
    on every integer value in its envelope ``[L_k, U_k]`` and as possibly ``f = 1`` if on any.

    Contains the exact range of :func:`dp_bounds` (on an integer grid); equal to it for the
    one-sided indicator.
    """
    v = np.asarray(v, float)
    f = _below(theta) if f is None else f
    obs = ~np.isnan(v)
    hmin = hmax = int(np.sum(np.asarray(f(v[obs])).astype(np.int64)))
    T = v.size
    for s, e in nan_runs(v):
        n = e - s + 1
        a = v[s - 1] if s > 0 else None
        b = v[e + 1] if e < T - 1 else None
        Lk, Uk, _ = gap_envelopes(a, b, n, r, lo, hi)
        for lk, uk in zip(np.ceil(Lk - 1e-9), np.floor(Uk + 1e-9)):
            vals = np.asarray(f(np.arange(int(lk), int(uk) + 1)))
            hmin += int(vals.all())
            hmax += int(vals.any())
    return hmin, hmax


def _edges(obs):
    edge = np.ones(obs.size, bool)
    edge[0] = False
    edge[1:] = ~(obs[1:] & obs[:-1])  # constraint between minute t-1 and t
    return edge


def _propagate(lo_b, hi_b, edge, rate):
    lw, uw = lo_b.copy(), hi_b.copy()
    T = lw.size
    for t in range(1, T):
        if edge[t]:
            lw[t] = max(lw[t], lw[t - 1] - rate[t])
            uw[t] = min(uw[t], uw[t - 1] + rate[t])
    for t in range(T - 2, -1, -1):
        if edge[t + 1]:
            lw[t] = max(lw[t], lw[t + 1] - rate[t + 1])
            uw[t] = min(uw[t], uw[t + 1] + rate[t + 1])
    return lw, uw


def twopass_envelopes(v, r, delta=0.0, lo=LO, hi=HI):
    """Least and greatest feasible value of every minute under rate ``r`` and tolerance ``delta``.

    Returns ``(L, U, feasible)``; ``feasible`` is ``False`` when no trajectory meets the
    constraints (then ``L`` and ``U`` are not meaningful).
    """
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    lo_b = np.where(obs, np.maximum(lo, v - delta), lo)
    hi_b = np.where(obs, np.minimum(hi, v + delta), hi)
    lw, uw = _propagate(lo_b, hi_b, _edges(obs), np.full(v.size, float(r)))
    return lw, uw, bool(np.all(lw <= uw + 1e-9))


def twopass_bounds(v, r, delta=0.0, theta=THETA, lo=LO, hi=HI):
    """Range of minutes below ``theta`` from :func:`twopass_envelopes`: ``(Hmin, Hmax, feasible)``.

    >>> import numpy as np
    >>> twopass_bounds(np.array([60.0, np.nan, np.nan, 61.0]), 2)
    (4, 4, True)
    """
    lw, uw, ok = twopass_envelopes(v, r, delta, lo, hi)
    return int(np.sum(uw < theta)), int(np.sum(lw < theta)), ok


def hybrid_bounds(v, r, delta=0.0, theta=THETA, lo=LO, hi=HI):
    """Two-pass bounds after per-gap rate relaxation (never infeasible): ``(Hmin, Hmax)``.

    A gap whose recorded ends differ by more than ``r * (n + 1)`` gets the rate
    ``|b - a| / (n + 1)``, as in :func:`iohbounds.ladder.gap_envelopes`. Readings are not
    shifted, so the straight line between them is always feasible.
    """
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    T = v.size
    rate = np.full(T, float(r))  # rate[t] applies to the step (t-1, t)
    for s, e in nan_runs(v):
        if s > 0 and e < T - 1:
            need = abs(v[e + 1] - v[s - 1]) / (e - s + 2)
            rate[s:e + 2] = max(r, need)
    lo_b = np.where(obs, np.maximum(lo, v - delta), lo)
    hi_b = np.where(obs, np.minimum(hi, v + delta), hi)
    lw, uw = _propagate(lo_b, hi_b, _edges(obs), rate)
    if not np.all(lw <= uw + 1e-9):  # pragma: no cover - guaranteed by construction
        raise RuntimeError("relaxed constraints are infeasible")
    return int(np.sum(uw < theta)), int(np.sum(lw < theta))
