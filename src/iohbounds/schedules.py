"""Recording schedules: turn a complete minute trace into the record a monitor would keep.

These are used to *simulate* intermittent recording on synthetic or near-complete traces,
so that the methods can be studied and calibrated where the truth is known. Every function
takes a complete minute trace ``x`` (``nan`` where the trace itself has no value) and
returns a minute vector of the same length: the value at a kept minute, ``nan`` elsewhere.
A kept minute whose trace value is missing gives no reading.
"""
from __future__ import annotations

import math

import numpy as np

from .ladder import LIMIT, THETA

#: An illustrative mixture of cuff intervals (minutes, probabilities). It is invented for
#: examples and is not estimated from any patient data; pass your own where it matters.
EXAMPLE_INTERVALS = ((2, 3, 4, 5, 10, 15), (0.10, 0.45, 0.10, 0.25, 0.07, 0.03))


def mask(x, kept):
    """Minute vector with ``x`` at the kept minute indices (0-based) and ``nan`` elsewhere.

    >>> import numpy as np
    >>> mask(np.array([70.0, 71, 72, 73]), [0, 2, 9])
    array([70., nan, 72., nan])
    """
    x = np.asarray(x, float)
    v = np.full(x.size, np.nan)
    idx = np.array(sorted({int(k) for k in kept if 0 <= int(k) < x.size}), dtype=np.int64)
    if idx.size:
        v[idx] = x[idx]
    return v


def fixed_interval(x, k, start=0):
    """A reading every ``k`` minutes from minute ``start``.

    >>> import numpy as np
    >>> fixed_interval(np.arange(70.0, 77.0), 3, start=1)
    array([nan, 71., nan, nan, 74., nan, nan])
    """
    if int(k) < 1:
        raise ValueError("k must be at least 1")
    return mask(x, range(int(start), len(x), int(k)))


def random_start(k, rng):
    """A start minute drawn uniformly from ``0 .. k - 1``, as for a monitor started at a random phase."""
    return int(rng.integers(0, int(k)))


def random_intervals(x, rng, intervals=EXAMPLE_INTERVALS, start=0):
    """Readings separated by intervals drawn independently from a discrete distribution.

    ``intervals`` is ``(values, probabilities)``; the probabilities are normalised.
    """
    vals, p = intervals
    p = np.asarray(p, float)
    p = p / p.sum()
    kept, t = [], int(start)
    while t < len(x):
        kept.append(t)
        t += int(rng.choice(vals, p=p))
    return mask(x, kept)


def donor_pattern(x, minutes, shift=0):
    """Re-use the reading times of another (donor) record: keep minute ``m - shift`` for every
    donor minute ``m`` (minutes counted from the start of each window)."""
    return mask(x, [int(m) - int(shift) for m in minutes])


def margin_schedule(x, r_p, delta_p=0.0, max_gap=5, slack=False, theta=THETA, limit=LIMIT,
                    noise=0.0, rng=None):
    """Margin-based adaptive cuff schedule.

    After a reading ``y`` the next one is due after ``floor((y - delta_p - theta) / r_p) + 1``
    minutes (1 minute if ``y - delta_p < theta``), clipped to ``1 .. max_gap``. If the
    pressure changes by at most ``r_p`` per minute, no unrecorded minute can then be below
    ``theta``, so the running count of low minutes is exact under that assumption.

    With ``slack=True``, once the low minutes counted so far exceed ``limit`` (the case is
    already flagged) the schedule falls back to ``max_gap``. Only past readings are used.

    With ``noise > 0`` each reading is the trace value plus Gaussian noise of that SD, rounded
    to whole mmHg (``rng`` required). A minute whose trace value is missing gives no reading
    and the schedule moves on by one minute.
    """
    if r_p <= 0:
        raise ValueError("r_p must be positive")
    if noise > 0 and rng is None:
        raise ValueError("noise needs an rng")
    x = np.asarray(x, float)
    v = np.full(x.size, np.nan)
    t = c = 0
    while t < x.size:
        y = x[t]
        if math.isnan(y):
            t += 1
            continue
        if noise > 0:
            y = float(np.round(y + rng.normal(0.0, noise)))
        v[t] = y
        if y < theta:
            c += 1
        if slack and c > limit:
            d = max_gap
        elif y - delta_p >= theta:
            d = min(max(int(math.floor((y - delta_p - theta) / r_p)) + 1, 1), max_gap)
        else:
            d = 1
        t += d
    return v


def readings_per_hour(v):
    """Number of kept minutes per hour of window."""
    v = np.asarray(v, float)
    return float(np.sum(~np.isnan(v)) / (v.size / 60.0)) if v.size else 0.0
