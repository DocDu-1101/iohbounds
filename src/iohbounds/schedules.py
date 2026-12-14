"""Recording schedules: turn a complete minute trace into the record a monitor would keep.

These are used to *simulate* intermittent recording on synthetic or near-complete traces,
so that methods can be studied where the truth is known. Every function
takes a complete minute trace ``x`` (``nan`` where the trace itself has no value) and
returns a minute vector of the same length: the value at a kept minute, ``nan`` elsewhere.
A kept minute whose trace value is missing gives no reading.
"""
from __future__ import annotations

import numpy as np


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


def readings_per_hour(v):
    """Number of kept minutes per hour of window."""
    v = np.asarray(v, float)
    return float(np.sum(~np.isnan(v)) / (v.size / 60.0)) if v.size else 0.0
