"""Bounds under stated assumptions about the unrecorded time, for many cases at once.

:mod:`iohbounds.ladder` works on one minute grid at a time. This module states an assumption
as an object, applies it to cases given as readings and windows (the same cases that
:func:`~iohbounds.compare.compare_rules` takes) and compares several assumptions on the same
cases:

* **Level 1** (``Assumption(level=1, carry=c)``): no assumption about unrecorded minutes,
  optionally after carrying each recorded value forward for up to ``c`` minutes (a
  specification-style rule).
* **Level 2** (``Assumption(level=2, r=r, delta=d)``): mean arterial pressure (MAP) changes by
  at most ``r`` mmHg per minute in unrecorded minutes and stays within 20 to 200 mmHg; each
  reading is exact (``d = 0``) or known to within ``+/- d`` mmHg.

Each case is first reduced to a minute grid (:func:`~iohbounds.grid.minute_grid`: the median
of the readings in each minute of the window, direct MAP preferred). Under the assumption,
the number of minutes below ``theta`` lies between ``H_min`` and ``H_max``; the case is
flagged when even ``H_min`` exceeds the limit, not flagged when even ``H_max`` does not, and
indeterminate otherwise. The level-2 bounds are exact: both ends are reached by pressure
courses that obey the assumption.

How a rate ``r`` can be chosen with a guarantee on the error is described in
:mod:`iohbounds.calibrate`.
"""
from __future__ import annotations

from dataclasses import dataclass, fields

import numpy as np

from .compare import Comparison, _as_cases
from .exposure import FLAG, INDET, LIMIT, NOFLAG, THETA
from .grid import minute_grid
from .ladder import HI, LO, level1_bounds, level2_bounds, level2_bounds_delta


@dataclass(frozen=True)
class Assumption:
    """An assumption about the unrecorded minutes (see the module documentation).

    **level** is 1 or 2. **carry** (level 1) is the carry-forward limit in minutes, 0 for
    none. **r** (level 2) is the largest change in mmHg per minute; **delta** (level 2) the
    tolerance of each reading in mmHg. **source** restricts the readings to ``"art"`` or
    ``"cuff"`` (``None``: both). **name** labels the assumption in tables.

    >>> Assumption(level=2, r=3).label
    'level 2, r = 3'
    """

    level: int = 1
    carry: int = 0
    r: float | None = None
    delta: float = 0.0
    source: str | None = None
    name: str = ""

    def __post_init__(self):
        if self.level not in (1, 2):
            raise ValueError("level must be 1 or 2")
        if self.level == 1:
            if self.r is not None or self.delta:
                raise ValueError("r and delta belong to level 2")
            if int(self.carry) != self.carry or self.carry < 0:
                raise ValueError("carry must be a whole number of minutes, 0 or more")
        else:
            if self.r is None or not self.r > 0:
                raise ValueError("level 2 needs a rate r > 0 (mmHg per minute)")
            if self.carry:
                raise ValueError("carry belongs to level 1")
            if self.delta < 0:
                raise ValueError("delta must be 0 or more")
        if self.source not in (None, "art", "cuff"):
            raise ValueError("source must be 'art', 'cuff' or None")

    @property
    def label(self) -> str:
        """``name`` if given, else a short description such as ``"level 2, r = 3"``."""
        if self.name:
            return self.name
        if self.level == 1:
            s = "level 1" + (f", carry {self.carry:g} min" if self.carry else "")
        else:
            s = f"level 2, r = {self.r:g}" + (f", delta = {self.delta:g}" if self.delta else "")
        return s + (f", {self.source} only" if self.source else "")

    def describe(self, limit: float = LIMIT, theta: float = THETA, strict: bool = True) -> str:
        """A methods paragraph for this assumption and the indicator.

        >>> print(Assumption(level=2, r=3).describe())  # doctest: +NORMALIZE_WHITESPACE
        Readings were reduced to one value per minute of the window (the median of the readings
        in that minute, using directly measured MAP where available), from both arterial and
        cuff readings. Unrecorded minutes were bounded by assuming that MAP changed by at most 3
        mmHg per minute and stayed between 20 and 200 mmHg; where two readings needed a faster
        change, the rate of that gap was raised to the smallest value that allowed it. Readings
        were taken as exact. A case was flagged when every pressure course allowed by the record
        and the assumption had more than 15 minutes with MAP below 65 mmHg, not flagged when none
        had, and indeterminate otherwise.
        """
        src = {"art": "from arterial readings only", "cuff": "from cuff readings only",
               None: "from both arterial and cuff readings"}[self.source]
        out = [("Readings were reduced to one value per minute of the window (the median of the "
                "readings in that minute, using directly measured MAP where available), " + src + ".")]
        if self.level == 1:
            if self.carry:
                out.append(f"Each recorded minute's value was carried forward to the next recorded minute "
                           f"for at most {self.carry:g} minutes including its own; minutes left without a "
                           "value were treated as unknown, with no assumption about them.")
            else:
                out.append("Minutes without a reading were treated as unknown, with no assumption about them.")
        else:
            out.append(f"Unrecorded minutes were bounded by assuming that MAP changed by at most {self.r:g} "
                       f"mmHg per minute and stayed between {LO:g} and {HI:g} mmHg; where two readings needed "
                       "a faster change, the rate of that gap was raised to the smallest value that allowed it.")
            out.append("Readings were taken as exact." if not self.delta else
                       f"Each reading was taken to be within {self.delta:g} mmHg of the true value.")
        word = "more than" if strict else "at least"
        out.append(f"A case was flagged when every pressure course allowed by the record and the "
                   f"assumption had {word} {limit:g} minutes with MAP below {theta:g} mmHg, not flagged "
                   "when none had, and indeterminate otherwise.")
        return " ".join(out)


@dataclass(frozen=True)
class Bounds:
    """Range of the minutes below the threshold that a record and an assumption allow.

    **H_min**, **H_max**: smallest and largest possible number of minutes below ``theta``;
    **minutes**: length of the window in whole minutes; **recorded**: minutes with a reading;
    **relaxed**: gaps whose readings needed a faster change than ``r`` (level 2 with exact
    readings; otherwise 0).
    """

    H_min: int
    H_max: int
    minutes: int
    recorded: int
    relaxed: int = 0

    def classify(self, limit: float = LIMIT, strict: bool = True) -> str:
        """``"flagged"``, ``"not flagged"`` or ``"indeterminate"``.

        >>> Bounds(16, 30, 60, 40).classify(), Bounds(3, 15, 60, 40).classify(), Bounds(10, 20, 60, 40).classify()
        ('flagged', 'not flagged', 'indeterminate')
        """
        if strict:
            if self.H_min > limit:
                return FLAG
            return NOFLAG if self.H_max <= limit else INDET
        if self.H_min >= limit:
            return FLAG
        return NOFLAG if self.H_max < limit else INDET


def bounds(readings, ws: float, we: float, assumption: Assumption, theta: float = THETA) -> Bounds:
    """Bounds of one case (readings in a window ``[ws, we)`` in seconds) under an assumption.

    >>> from iohbounds import make_readings
    >>> r = make_readings([0, 600], [75, 75], source="cuff")      # readings at 0 and 10 min
    >>> bounds(r, 0, 660, Assumption(level=1))
    Bounds(H_min=0, H_max=9, minutes=11, recorded=2, relaxed=0)
    >>> bounds(r, 0, 660, Assumption(level=2, r=3))
    Bounds(H_min=0, H_max=3, minutes=11, recorded=2, relaxed=0)
    """
    v = minute_grid(readings, ws, we, source=assumption.source)
    recorded = int(np.sum(~np.isnan(v)))
    if assumption.level == 1:
        lo_, hi_, _ = level1_bounds(v, theta, carry=int(assumption.carry))
        return Bounds(int(lo_), int(hi_), int(v.size), recorded)
    if assumption.delta:
        lo_, hi_ = level2_bounds_delta(v, assumption.r, assumption.delta, theta)
        return Bounds(int(lo_), int(hi_), int(v.size), recorded)
    lo_, hi_, relaxed = level2_bounds(v, assumption.r, theta)
    return Bounds(int(lo_), int(hi_), int(v.size), recorded, int(relaxed))


def compare_assumptions(cases, assumptions, limit: float = LIMIT, strict: bool = True,
                        theta: float = THETA) -> Comparison:
    """Bounds and three-way class of every case under every assumption.

    ``cases`` as in :func:`~iohbounds.compare.compare_rules`; ``assumptions`` a dictionary
    ``{name: Assumption}`` or a sequence of assumptions (named by their ``label``). The result
    is a :class:`~iohbounds.compare.Comparison`, so shares, cross-tabulations, Cohen's kappa
    and the per-case table work as for rules (its ``exposures`` hold :class:`Bounds`).

    >>> from iohbounds import make_readings
    >>> cases = {"a": (make_readings([0, 600, 1200], [60, 60, 60], source="cuff"), 0, 1260)}
    >>> res = compare_assumptions(cases, [Assumption(level=1), Assumption(level=2, r=1)])
    >>> [(s["rule"], s["flagged"], s["indeterminate"]) for s in res.summary()]
    [('level 1', 0, 1), ('level 2, r = 1', 1, 0)]
    >>> [(row["rule"], row["H_min"], row["H_max"]) for row in res.rows()]
    [('level 1', 3, 21), ('level 2, r = 1', 19, 21)]
    """
    ids, data = _as_cases(cases)
    if isinstance(assumptions, dict):
        names, items = list(assumptions), list(assumptions.values())
    else:
        items = list(assumptions)
        names = None
    if not items:
        raise ValueError("give at least one assumption")
    for a in items:
        if not isinstance(a, Assumption):
            raise TypeError("assumptions must be Assumption objects")
    names = names if names is not None else [a.label for a in items]
    if len(set(names)) != len(names):
        raise ValueError("two assumptions have the same name; give each a name")
    res, cls = [], np.empty((len(items), len(ids)), dtype=object)
    for j, a in enumerate(items):
        row = []
        for i, (r, ws, we) in enumerate(data):
            b = bounds(r, ws, we, a, theta)
            row.append(b)
            cls[j, i] = b.classify(limit, strict)
        res.append(tuple(row))
    return Comparison(tuple(ids), tuple(names), tuple(items), tuple(res), cls, float(limit), bool(strict))


__all__ = ["Assumption", "Bounds", "bounds", "compare_assumptions"]
