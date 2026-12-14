"""Exposure measures and the three-way classification of a duration-threshold indicator.

From the coverage of one case (see :mod:`iohbounds.coverage`) this module counts

* ``H``: minutes with MAP below the threshold (default 65 mmHg);
* ``U``: minutes of the window that no value covers (unknown);
* the area under the threshold, the time-weighted average, the number of episodes, and more.

A duration-threshold indicator such as "more than 15 cumulative minutes with MAP below
65 mmHg" can then be classified without any assumption about the uncovered time:

* **flagged** whatever happened in the uncovered time, when ``H > limit``;
* **not flagged** whatever happened, when ``H + U <= limit``;
* **indeterminate** otherwise: the record cannot decide the indicator under this rule.

With ``strict=False`` the indicator is "at least ``limit`` minutes" (``H >= limit`` flags,
``H + U < limit`` does not).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .coverage import RESEARCH_15, Rule, Segments, coverage_with_values
from .readings import Readings

THETA = 65.0
THETA2 = 55.0
LIMIT = 15.0

FLAG = "flagged"
NOFLAG = "not flagged"
INDET = "indeterminate"


@dataclass(frozen=True)
class Exposure:
    """Exposure of one case under one rule. Durations are in minutes; area in mmHg x minutes."""

    duration: float
    covered: float
    uncovered: float
    minutes_below: float
    minutes_below2: float
    area_below: float
    twa: float
    n_episodes: int
    longest_episode: float
    min_value: float
    theta: float
    theta2: float

    @property
    def H(self) -> float:
        """Minutes below ``theta`` (alias of ``minutes_below``)."""
        return self.minutes_below

    @property
    def U(self) -> float:
        """Uncovered minutes (alias of ``uncovered``)."""
        return self.uncovered

    def classify(self, limit: float = LIMIT, strict: bool = True) -> str:
        """Three-way classification of the indicator (see :func:`classify`)."""
        return classify(self.minutes_below, self.uncovered, limit, strict)


def classify(H: float, U: float, limit: float = LIMIT, strict: bool = True) -> str:
    """Classify a duration-threshold indicator from known low minutes ``H`` and unknown minutes ``U``.

    >>> classify(21, 0), classify(3, 12), classify(11, 19)
    ('flagged', 'not flagged', 'indeterminate')
    """
    if strict:
        if H > limit:
            return FLAG
        if H + U <= limit:
            return NOFLAG
        return INDET
    if H >= limit:
        return FLAG
    if H + U < limit:
        return NOFLAG
    return INDET


def summarize(seg: Segments, ws: float, we: float, theta: float = THETA, theta2: float = THETA2,
              min_value: float = np.nan) -> Exposure:
    """Exposure measures from coverage ``seg`` of the window ``[ws, we]`` (seconds)."""
    dur = (we - ws) / 60.0
    ln = (seg.b - seg.a) / 60.0
    low = seg.v < theta
    cov = float(np.sum(ln))
    H = float(np.sum(ln[low]))
    H2 = float(np.sum(ln[seg.v < theta2]))
    area = float(np.sum(np.maximum(theta - seg.v, 0.0) * ln))
    twa = area / cov if cov > 0 else np.nan
    n_ep, longest = 0, 0.0
    if low.any():
        a, b, l = seg.a[low], seg.b[low], ln[low]
        brk = np.r_[True, np.abs(a[1:] - b[:-1]) > 1e-6]
        ep = np.cumsum(brk)
        sums = np.bincount(ep, weights=l)[1:]
        n_ep, longest = int(sums.size), float(sums.max())
    return Exposure(duration=dur, covered=cov, uncovered=max(dur - cov, 0.0), minutes_below=H,
                    minutes_below2=H2, area_below=area, twa=twa, n_episodes=n_ep,
                    longest_episode=longest, min_value=float(min_value), theta=theta, theta2=theta2)


def exposure(readings: Readings, ws: float, we: float, rule: Rule = RESEARCH_15,
             theta: float = THETA, theta2: float = THETA2) -> Exposure:
    """Exposure of one case's window ``[ws, we]`` (seconds) under ``rule``.

    ``min_value`` is the lowest value the rule uses (after merging readings at the same time).

    >>> from iohbounds import make_readings
    >>> r = make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80])
    >>> e = exposure(r, 0, 2400)                    # 15-minute carry-forward
    >>> e.H, e.U, e.classify()
    (21.0, 9.0, 'flagged')
    """
    seg, vals = coverage_with_values(readings, ws, we, rule)
    mv = float(np.min(vals)) if vals.size else np.nan
    return summarize(seg, ws, we, theta, theta2, mv)
