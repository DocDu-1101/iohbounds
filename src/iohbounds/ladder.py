"""The assumption ladder: what a gappy record can say about a duration-threshold indicator.

A case is a minute grid (see :mod:`iohbounds.grid`): one MAP value per minute of the window,
``nan`` where nothing was recorded. The indicator is "more than ``limit`` minutes with MAP
below ``theta``". Each rung of the ladder adds one stated assumption about the unrecorded
minutes and returns the range of the number of low minutes that the record and the
assumption allow:

* **Level 1** - no assumption (or, optionally, a specification's carry-forward). The range
  runs from the recorded low minutes to that plus every unrecorded minute.
* **Level 2** - the pressure changes by at most ``r`` mmHg per minute in the unrecorded
  minutes and stays within ``[lo, hi]``. The bounds are exact (sharp) on the grid: both ends
  are attained by trajectories that obey the assumption.
* **Level 3** - the unrecorded minutes follow a Gaussian random walk bridged between the
  neighbouring readings; the result is a probability that the case is flagged.

A decision is three-state: ``+1`` flagged, ``-1`` not flagged, ``0`` indeterminate (the
record and the assumption allow both). Level 2 with ``r -> infinity`` equals level 1.
"""
from __future__ import annotations

import numpy as np

THETA = 65.0
LIMIT = 15
LO, HI = 20.0, 200.0

FLAGGED, NOT_FLAGGED, INDETERMINATE = 1, -1, 0


def nan_runs(v):
    """Yield ``(start, end)`` (inclusive) of every maximal run of ``nan`` in ``v``."""
    isn = np.isnan(np.asarray(v, float))
    if not isn.any():
        return
    d = np.diff(np.concatenate(([0], isn.astype(np.int8), [0])))
    for s, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1):
        yield int(s), int(e)


def decide(hmin, hmax, limit=LIMIT, strict=True):
    """Three-state decision from the range ``[hmin, hmax]`` of possible low minutes.

    ``strict=True`` is the indicator "more than ``limit``"; ``False`` is "at least ``limit``".

    >>> decide(16, 20), decide(0, 15), decide(10, 20)
    (1, -1, 0)
    """
    if strict:
        if hmin > limit:
            return FLAGGED
        if hmax <= limit:
            return NOT_FLAGGED
        return INDETERMINATE
    if hmin >= limit:
        return FLAGGED
    if hmax < limit:
        return NOT_FLAGGED
    return INDETERMINATE


def level1_bounds(v, theta=THETA, carry=0):
    """Level 1: range of low minutes with no assumption about unrecorded minutes.

    With ``carry = c > 1`` each recorded value is first carried forward to the next recorded
    minute, covering at most ``c`` minutes including its own (a specification-style rule);
    covered minutes count as recorded and the rest stay unknown.

    Returns ``(H, H + U, H)``: the bounds and, last, the count of a rule that treats unknown
    minutes as not low.

    >>> import numpy as np
    >>> level1_bounds(np.array([60, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 70.0]), carry=5)
    (5, 7, 5)
    """
    v = np.asarray(v, float)
    if carry <= 1:
        obs = ~np.isnan(v)
        H = int(np.sum(v[obs] < theta))
        U = int(np.sum(~obs))
        return H, H + U, H
    T = v.size
    filled = np.full(T, np.nan)
    idx = np.flatnonzero(~np.isnan(v))
    for j, t in enumerate(idx):
        nxt = idx[j + 1] if j + 1 < idx.size else T
        filled[t:min(nxt, t + carry, T)] = v[t]
    H = int(np.sum(filled[~np.isnan(filled)] < theta))
    U = int(np.sum(np.isnan(filled)))
    return H, H + U, H


def gap_envelopes(a, b, n, r, lo=LO, hi=HI):
    """Lower and upper envelopes of the ``n`` unrecorded minutes of one gap under level 2.

    ``a`` and ``b`` are the recorded values just before and just after the gap (``None`` at
    the edge of the window). If the two recorded values themselves need a faster change than
    ``r``, the rate is raised for this gap to the smallest value that makes it feasible, which
    keeps decisions monotone in ``r``. Returns ``(L, U, r_eff)``.
    """
    k = np.arange(1, n + 1, dtype=float)
    r_eff = float(r)
    if a is not None and b is not None:
        need = abs(b - a) / (n + 1)
        if need > r_eff:
            r_eff = need
    L = np.full(n, float(lo))
    U = np.full(n, float(hi))
    if a is not None:
        L = np.maximum(L, a - r_eff * k)
        U = np.minimum(U, a + r_eff * k)
    if b is not None:
        kb = (n + 1) - k
        L = np.maximum(L, b - r_eff * kb)
        U = np.minimum(U, b + r_eff * kb)
    return L, U, r_eff


def level2_bounds(v, r, theta=THETA, lo=LO, hi=HI):
    """Level 2: exact range of low minutes when unrecorded minutes change by at most ``r`` per minute.

    The range is taken over every trajectory that matches each recorded minute, stays in
    ``[lo, hi]`` and changes by at most ``r`` mmHg per minute inside each gap. The upper
    envelope of every gap is itself such a trajectory, and so is the lower one, so both
    bounds are attained.

    Returns ``(Hmin, Hmax, n_relaxed)``, where ``n_relaxed`` counts gaps whose recorded ends
    needed a faster rate than ``r``.

    >>> import numpy as np
    >>> v = np.array([75.0] + [np.nan] * 9 + [75.0])
    >>> level2_bounds(v, 2)[:2], level2_bounds(v, 3)[:2]
    ((0, 0), (0, 3))
    """
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    hmin = hmax = int(np.sum(v[obs] < theta))
    relaxed = 0
    T = v.size
    for s, e in nan_runs(v):
        n = e - s + 1
        a = v[s - 1] if s > 0 else None
        b = v[e + 1] if e < T - 1 else None
        if a is None and b is None:
            hmax += n
            continue
        L, U, r_eff = gap_envelopes(a, b, n, r, lo, hi)
        relaxed += int(r_eff > r)
        hmin += int(np.sum(U < theta))
        hmax += int(np.sum(L < theta))
    return hmin, hmax, relaxed


def level2_bounds_delta(v, r, delta=0.0, theta=THETA, lo=LO, hi=HI):
    """Level 2 with a measurement tolerance: each reading ``y`` is only known to lie in
    ``[y - delta, y + delta]``.

    A recorded minute is certainly low if ``y + delta < theta`` and possibly low if
    ``y - delta < theta``; a gap's lower envelope starts from the readings minus ``delta`` and
    its upper envelope from the readings plus ``delta``. With ``delta = 0`` this equals
    :func:`level2_bounds`. Returns ``(Hmin, Hmax)``. The bounds are attained whenever no gap
    needs rate relaxation; see :func:`iohbounds.exact.twopass_bounds` for the whole-record
    version.

    >>> import numpy as np
    >>> level2_bounds_delta(np.array([66.0, np.nan, 66.0]), 1, delta=2)
    (0, 3)
    """
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    hmin = int(np.sum(v[obs] + delta < theta))
    hmax = int(np.sum(v[obs] - delta < theta))
    T = v.size
    for s, e in nan_runs(v):
        n = e - s + 1
        a = v[s - 1] if s > 0 else None
        b = v[e + 1] if e < T - 1 else None
        if a is None and b is None:
            hmax += n
            continue
        Lk, _, _ = gap_envelopes(None if a is None else a - delta,
                                 None if b is None else b - delta, n, r, lo, hi)
        _, Uk, _ = gap_envelopes(None if a is None else a + delta,
                                 None if b is None else b + delta, n, r, lo, hi)
        hmin += int(np.sum(Uk < theta))
        hmax += int(np.sum(Lk < theta))
    return hmin, hmax


def level3_prob(v, sigma, n_sim=1000, theta=THETA, limit=LIMIT, lo=LO, hi=HI, rng=None,
                screen_r=None, strict=True):
    """Level 3: probability that the case is flagged under a Gaussian random-walk bridge.

    Each unrecorded minute follows a random walk with step standard deviation ``sigma``,
    bridged between the neighbouring recorded minutes (a one-sided walk at the window
    edges) and clipped to ``[lo, hi]``. Given the record, gaps are independent. A gap that
    cannot contain a low minute even under the loose rate bound ``screen_r`` (default
    ``8 * sigma``) is skipped. A window with no recorded minute at all is not supported.
    """
    rng = np.random.default_rng() if rng is None else rng
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    if not obs.any():
        raise ValueError("level 3 needs at least one recorded minute")
    total = np.full(n_sim, int(np.sum(v[obs] < theta)), dtype=np.int64)
    T = v.size
    screen_r = 8 * sigma if screen_r is None else screen_r
    for s, e in nan_runs(v):
        n = e - s + 1
        a = v[s - 1] if s > 0 else None
        b = v[e + 1] if e < T - 1 else None
        Ls, _, _ = gap_envelopes(a, b, n, screen_r, lo, hi)
        if np.all(Ls >= theta):
            continue
        W = np.cumsum(rng.normal(0.0, sigma, size=(n_sim, n + 1)), axis=1)
        k = np.arange(1, n + 1)
        if a is not None and b is not None:
            x = a + (b - a) * (k / (n + 1))[None, :] + (W[:, :n] - (k / (n + 1))[None, :] * W[:, [n]])
        elif a is not None:
            x = a + W[:, :n]
        else:
            x = b + W[:, :n][:, ::-1]
        total += np.sum(np.clip(x, lo, hi) < theta, axis=1)
    flagged = total > limit if strict else total >= limit
    return float(np.mean(flagged))


def decide_prob(p, lam):
    """Three-state decision from a probability ``p`` with confidence level ``lam`` in ``[0.5, 1]``."""
    if p >= lam:
        return FLAGGED
    if p <= 1 - lam:
        return NOT_FLAGGED
    return INDETERMINATE


def fit_ar1(refs):
    """Fit ``phi`` and the innovation SD ``s`` of an AR(1) model on deviations from each
    reference trace's median (pooled least squares). ``refs`` is a list of complete minute
    traces, for example calibration cases. Returns ``(phi, s)``."""
    num = den = 0.0
    devs = []
    for x in refs:
        d = np.asarray(x, float) - np.median(x)
        devs.append(d)
        num += float(np.sum(d[1:] * d[:-1]))
        den += float(np.sum(d[:-1] ** 2))
    if den == 0:
        raise ValueError("reference traces have no variation")
    phi = num / den
    res = np.concatenate([d[1:] - phi * d[:-1] for d in devs])
    return float(phi), float(np.std(res))


def level3_prob_ou(v, phi, s, mu=None, n_sim=1000, theta=THETA, limit=LIMIT, lo=LO, hi=HI,
                   rng=None, strict=True):
    """Level 3 with a mean-reverting (AR(1) / Ornstein-Uhlenbeck) bridge instead of a random walk.

    Unrecorded minutes follow ``x_{t+1} = mu + phi (x_t - mu) + e_t`` with ``e_t ~ N(0, s^2)``,
    started at the reading before the gap and conditioned exactly on the reading after it.
    ``mu`` defaults to the median of the case's readings. ``0 < phi < 1``.
    """
    rng = np.random.default_rng() if rng is None else rng
    if not 0 < phi < 1:
        raise ValueError("phi must be in (0, 1)")
    v = np.asarray(v, float)
    obs = ~np.isnan(v)
    if not obs.any():
        raise ValueError("level 3 needs at least one recorded minute")
    mu = float(np.median(v[obs])) if mu is None else float(mu)
    total = np.full(n_sim, int(np.sum(v[obs] < theta)), dtype=np.int64)
    T = v.size
    for st, en in nan_runs(v):
        n = en - st + 1
        a = v[st - 1] if st > 0 else None
        b = v[en + 1] if en < T - 1 else None
        Ls, _, _ = gap_envelopes(a, b, n, 8 * s, lo, hi)
        if np.all(Ls >= theta):
            continue
        start = a if a is not None else b
        e = rng.normal(0.0, s, size=(n_sim, n + 1))
        x = np.empty((n_sim, n + 1))
        prev = np.full(n_sim, start - mu)
        for k in range(n + 1):
            prev = phi * prev + e[:, k]
            x[:, k] = prev
        x += mu
        if a is not None and b is not None:
            k = np.arange(1, n + 2)
            var = s ** 2 * (1 - phi ** (2 * k)) / (1 - phi ** 2)
            w = phi ** (n + 1 - k[:n]) * var[:n] / var[n]
            x = x[:, :n] + w[None, :] * (b - x[:, [n]])
        else:
            x = x[:, :n]
            if a is None:
                x = x[:, ::-1]
        total += np.sum(np.clip(x, lo, hi) < theta, axis=1)
    flagged = total > limit if strict else total >= limit
    return float(np.mean(flagged))
