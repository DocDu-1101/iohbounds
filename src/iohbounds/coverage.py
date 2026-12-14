"""Computation rules: which readings are used and how long each one counts.

A *rule* turns the readings of one case into *coverage*: a set of non-overlapping time
segments ``[a, b)`` (seconds), each carrying one MAP value. Time in the window that no
segment covers is *uncovered*; nothing is known about the pressure there.

A rule fixes three choices, each of which changes the indicator in real data:

* **source** - which readings are used when a case has both arterial and cuff readings:

  - ``"case"``: one source for the whole case: arterial if the case has at least
    ``art_min`` arterial readings in the window, otherwise cuff;
  - ``"time"``: at each time point, arterial if an arterial reading exists there,
    otherwise cuff;
  - ``"max"``: at each time point, the higher of the two sources.

* **carry_min** - each value counts until the next value, but for at most this many minutes.
* **order** (only with ``source="max"``) - ``"combine"`` merges the sources first and then
  carries the merged series forward; ``"separate"`` carries each source forward on its own
  and then takes the higher value at every instant.

Artifact handling comes first: readings with a missing MAP or a MAP outside ``lo`` to ``hi``
are dropped and, optionally, isolated spikes are dropped (**spike_mmhg**, **spike_gap_min**)
and each source is smoothed by a running median over **running_median_n** readings (see
:func:`~iohbounds.readings.filter_artifacts`). These filters act on the whole record of the
case, before it is restricted to the window, so the arterial count of ``source="case"`` is
taken after them.

Optionally, **median_min** replaces the arterial series by medians over consecutive windows
of that many minutes (a lower time resolution, as some specifications use). A window starts
at ``ws + median_phase_min`` and every ``median_min`` minutes after (a shorter first window
before the phase point is kept); it is *valid* if the arterial record covers at least
``median_obs_min`` minutes of it (each arterial reading counting for at most
``median_carry_min`` minutes) and its value is the median of the arterial readings inside
it. A valid median covers its own window only and is **not** carried forward. Cuff values
are then combined with the medians (the higher value where both exist) and carried forward,
but a carry stops where a median window begins; a cuff value that loses its whole minute to
a higher median is not carried at all.
"""
from __future__ import annotations

from dataclasses import dataclass, fields

import numpy as np

from .readings import ART, CUFF, MAP_HI, MAP_LO, Readings, collapse, filter_artifacts, in_window


@dataclass(frozen=True)
class Rule:
    """A computation rule. See the module documentation for the meaning of each field."""

    source: str = "case"
    carry_min: float = 15.0
    art_min: int = 10
    order: str = "combine"
    floor_minute: bool = False
    lo: float = MAP_LO
    hi: float = MAP_HI
    median_min: float | None = None
    median_phase_min: float = 0.0
    median_obs_min: float = 4.0
    median_carry_min: float = 2.0
    name: str = ""
    spike_mmhg: float | None = None
    spike_gap_min: float = 2.0
    running_median_n: int | None = None

    def __post_init__(self):
        if self.source not in ("case", "time", "max"):
            raise ValueError("source must be 'case', 'time' or 'max'")
        if self.order not in ("combine", "separate"):
            raise ValueError("order must be 'combine' or 'separate'")
        if self.order == "separate" and self.source != "max":
            raise ValueError("order='separate' is defined only for source='max'")
        if not self.carry_min > 0:
            raise ValueError("carry_min must be positive")
        if self.spike_mmhg is not None and not self.spike_mmhg > 0:
            raise ValueError("spike_mmhg must be positive")
        if not self.spike_gap_min > 0:
            raise ValueError("spike_gap_min must be positive")
        if self.running_median_n is not None:
            n = self.running_median_n
            if isinstance(n, bool) or int(n) != n or n < 3 or n % 2 == 0:
                raise ValueError("running_median_n must be an odd number of at least 3")
        if self.median_min is not None:
            if not self.median_min > 0:
                raise ValueError("median_min must be positive")
            if self.source == "time" or self.order == "separate":
                raise ValueError("median windows are defined for source 'case' or 'max' with order 'combine'")

    def describe(self) -> str:
        """A methods paragraph that states every choice of this rule (see :mod:`iohbounds.describe`)."""
        from .describe import describe_rule
        return describe_rule(self)

    def to_dict(self) -> dict:
        """The fields of the rule as a dictionary (for example to store it as JSON next to results).

        >>> SPEC_5.to_dict()["carry_min"]
        5.0
        >>> Rule.from_dict(SPEC_5.to_dict()) == SPEC_5
        True
        """
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, d: dict) -> "Rule":
        """A rule from a dictionary of fields; unknown keys are an error."""
        known = {f.name for f in fields(cls)}
        unknown = sorted(set(d) - known)
        if unknown:
            raise ValueError(f"unknown rule fields: {unknown}")
        return cls(**d)


#: Research-style rule: one source per case, 15-minute carry-forward.
RESEARCH_15 = Rule(source="case", carry_min=15.0, name="one source per case, 15-minute carry-forward")
#: Approximation of a published specification: higher of two sources, combined before a 5-minute carry-forward.
SPEC_5 = Rule(source="max", carry_min=5.0, name="higher of two sources, combined, 5-minute carry-forward")


@dataclass(frozen=True)
class Segments:
    """Coverage of one case: segments ``[a[i], b[i])`` in seconds with value ``v[i]``, sorted and non-overlapping."""

    a: np.ndarray
    b: np.ndarray
    v: np.ndarray

    def __len__(self) -> int:
        return int(self.a.size)

    @staticmethod
    def empty() -> "Segments":
        z = np.zeros(0)
        return Segments(z, z.copy(), z.copy())

    def covered_seconds(self) -> float:
        return float(np.sum(self.b - self.a))


def carry_segments(t, v, ws: float, we: float, carry_s: float) -> Segments:
    """Coverage of one series of time points.

    Each value at time ``t[i]`` counts from ``max(t[i], ws)`` until the earliest of the next
    time point, ``t[i] + carry_s`` and ``we``. ``t`` must be sorted with no repeats.
    """
    t = np.asarray(t, float)
    v = np.asarray(v, float)
    if t.size == 0:
        return Segments.empty()
    if np.any(np.diff(t) <= 0):
        raise ValueError("time points must be strictly increasing")
    nxt = np.r_[t[1:], we]
    end = np.minimum(np.minimum(nxt, t + carry_s), we)
    start = np.maximum(t, ws)
    keep = end > start
    return Segments(start[keep], end[keep], v[keep])


def max_overlay(parts) -> Segments:
    """Pointwise maximum of several coverages: at every instant, the highest value covering it."""
    parts = [p for p in parts if len(p)]
    if not parts:
        return Segments.empty()
    a = np.concatenate([p.a for p in parts])
    b = np.concatenate([p.b for p in parts])
    v = np.concatenate([p.v for p in parts])
    br = np.unique(np.concatenate([a, b]))
    lo, hi = br[:-1], br[1:]
    mid = (lo + hi) / 2.0
    cov = (a[None, :] <= mid[:, None]) & (mid[:, None] < b[None, :])
    has = cov.any(axis=1)
    val = np.where(cov, v[None, :], -np.inf).max(axis=1)
    lo, hi, val = lo[has], hi[has], val[has]
    if lo.size == 0:
        return Segments.empty()
    # merge neighbours with the same value so that the result does not depend on the overlay
    keep = np.ones(lo.size, bool)
    keep[1:] = ~((np.abs(lo[1:] - hi[:-1]) < 1e-9) & (val[1:] == val[:-1]))
    grp = np.cumsum(keep) - 1
    a2 = lo[keep]
    b2 = np.zeros(a2.size)
    np.maximum.at(b2, grp, hi)
    return Segments(a2, b2, val[keep])


def prepare(readings: Readings, rule: Rule) -> Readings:
    """Step 1 of a rule: artifact handling of the whole record (see the module documentation)."""
    return filter_artifacts(readings, rule.lo, rule.hi, rule.spike_mmhg, rule.spike_gap_min * 60.0,
                            rule.running_median_n)


def source_used(readings: Readings, rule: Rule) -> str:
    """For ``source="case"``: the source the rule uses for this case (``"art"`` or ``"cuff"``).

    ``readings`` must already be cleaned and restricted to the window. The arterial count is
    taken before readings at the same time are merged.
    """
    n_art = int(np.sum(readings.source == ART))
    return ART if n_art >= rule.art_min else CUFF


def used_points(readings: Readings, ws: float, we: float, rule: Rule = RESEARCH_15):
    """The time points and values a rule uses, before carry-forward.

    Readings go through the rule's artifact handling (:func:`prepare`), are restricted to the
    window by their exact time and reduced to one value per time point. Returns a list of ``(t, v)`` array pairs:
    one pair, or one per source for ``order="separate"``.
    """
    r = in_window(prepare(readings, rule), ws, we)
    if len(r) == 0:
        return [(np.zeros(0), np.zeros(0))]
    if rule.source == "case":
        src = source_used(r, rule)
        p = collapse(r.select(r.source == src), by_source=False, floor_minute=rule.floor_minute)
        return [(p.t, p.value)]
    p = collapse(r, by_source=True, floor_minute=rule.floor_minute)
    if rule.source == "time":
        has_art = {t for t, s in zip(p.t.tolist(), p.source.tolist()) if s == ART}
        keep = np.array([(s == ART) or (t not in has_art) for t, s in zip(p.t.tolist(), p.source.tolist())])
        p = p.select(keep)
        return [(p.t, p.value)]
    if rule.order == "separate":
        return [(p.t[p.source == s], p.value[p.source == s]) for s in (ART, CUFF)]
    tt, inv = np.unique(p.t, return_inverse=True)
    vv = np.full(tt.size, -np.inf)
    np.maximum.at(vv, inv, p.value)
    return [(tt, vv)]


def window_medians(t, v, ws: float, we: float, length_s: float = 300.0, phase_s: float = 0.0,
                   min_obs_s: float = 240.0, carry_s: float = 120.0):
    """Valid window medians of one arterial series: arrays ``(t0, t1, m)`` in seconds.

    Windows are cut at ``ws``, ``ws + phase_s + k * length_s`` and ``we``. A window is valid if
    the series, each reading counting until the next one but at most ``carry_s``, covers at
    least ``min_obs_s`` of it and at least one reading falls inside ``[t0, t1)``.

    >>> import numpy as np
    >>> t = np.arange(0, 600, 60.0)
    >>> window_medians(t, [75, 75, 55, 55, 75, 70, 70, 70, 70, 70], 0, 600)
    (array([  0., 300.]), array([300., 600.]), array([75., 70.]))
    """
    t = np.asarray(t, float)
    v = np.asarray(v, float)
    sel = (t >= ws) & (t <= we)
    t, v = t[sel], v[sel]
    o = np.argsort(t, kind="stable")
    t, v = t[o], v[o]
    cuts = [ws, we]
    if ws + phase_s <= we:
        cuts += list(np.arange(ws + phase_s, we + 1e-9, length_s))
    b = np.unique(np.clip(np.asarray(cuts, float), ws, we))
    w0, w1 = b[:-1], b[1:]
    if t.size:
        nxt = np.r_[t[1:], we]
        i1 = np.minimum(np.minimum(nxt, t + carry_s), we)
        keep = i1 > t
        i0, i1 = t[keep], i1[keep]
    else:
        i0 = i1 = np.zeros(0)
    out0, out1, outm = [], [], []
    for a, c in zip(w0, w1):
        obs = float(np.sum(np.clip(np.minimum(i1, c) - np.maximum(i0, a), 0, None)))
        inside = v[(t >= a) & (t < c)]
        if obs >= min_obs_s - 1e-9 and inside.size:
            out0.append(a)
            out1.append(c)
            outm.append(float(np.median(inside)))
    return np.asarray(out0, float), np.asarray(out1, float), np.asarray(outm, float)


def _median_segments(ct, cv, t0, t1, m, ws, we, carry_s):
    """Combine cuff values (one per time point) with window medians; see the module notes."""
    ct = np.asarray(ct, float)
    cv = np.asarray(cv, float)
    sel = ct <= we
    ct, cv = ct[sel], cv[sel]
    o = np.argsort(ct, kind="stable")
    ct, cv = ct[o], cv[o]
    t0c, t1c = np.maximum(t0, ws), np.minimum(t1, we)
    k = t1c > t0c
    t0c, t1c, m = t0c[k], t1c[k], np.asarray(m, float)[k]
    ng = np.r_[ct[1:], we] if ct.size else np.zeros(0)
    r0 = np.maximum(ct, ws)
    r1 = np.minimum(np.minimum(ct + 60.0, ng), we)
    e = np.empty(ct.size)
    for i in range(ct.size):
        later = t1c > r1[i]
        nm = np.min(np.maximum(t0c[later], r1[i])) if later.any() else np.inf
        lost = np.any((t0c <= r0[i]) & (t1c >= r1[i]) & (m > cv[i]))
        e[i] = r1[i] if lost else min(ng[i], ct[i] + carry_s, we, nm)
    br = np.unique(np.concatenate([[ws, we], t0c, t1c, r0, r1, e]))
    br = br[(br >= ws) & (br <= we)]
    a, b = br[:-1], br[1:]
    keep = b > a
    a, b = a[keep], b[keep]
    mid = (a + b) / 2.0
    vals = np.full(a.size, np.nan)
    for j, x in enumerate(mid):
        med = m[(t0c <= x) & (x < t1c)]
        rec = cv[(r0 <= x) & (x < r1)]
        car = cv[(e > r1) & (r1 <= x) & (x < e)]
        if rec.size:
            vals[j] = max(rec[-1], med[-1]) if med.size else rec[-1]
        elif med.size:
            vals[j] = med[-1]
        elif car.size:
            vals[j] = car[-1]
    has = ~np.isnan(vals)
    return Segments(a[has], b[has], vals[has]), np.concatenate([cv, m])


def coverage_with_values(readings: Readings, ws: float, we: float, rule: Rule = RESEARCH_15):
    """Coverage under ``rule`` and the array of values the rule uses (for the lowest value)."""
    if not we > ws:
        raise ValueError("the window end must be after its start")
    carry_s = rule.carry_min * 60.0
    if rule.median_min is None:
        pts = used_points(readings, ws, we, rule)
        parts = [carry_segments(t, v, ws, we, carry_s) for t, v in pts]
        seg = parts[0] if len(parts) == 1 else max_overlay(parts)
        return seg, np.concatenate([v for _, v in pts])
    r = in_window(prepare(readings, rule), ws, we)
    p = collapse(r, by_source=True, floor_minute=rule.floor_minute)
    art, cuff = p.source == ART, p.source == CUFF
    if rule.source == "case":
        art_case = len(r) > 0 and source_used(r, rule) == ART
        ct, cv = (np.zeros(0), np.zeros(0)) if art_case else (p.t[cuff], p.value[cuff])
        use_art = art_case
    else:
        ct, cv = p.t[cuff], p.value[cuff]
        use_art = True
    if use_art:
        # with floor_minute the median windows start at the minute that contains ws
        mws = np.floor(ws / 60.0) * 60.0 if rule.floor_minute else ws
        t0, t1, m = window_medians(p.t[art], p.value[art], mws, we, rule.median_min * 60.0,
                                   rule.median_phase_min * 60.0, rule.median_obs_min * 60.0,
                                   rule.median_carry_min * 60.0)
    else:
        t0 = t1 = m = np.zeros(0)
    return _median_segments(ct, cv, t0, t1, m, ws, we, carry_s)


def coverage(readings: Readings, ws: float, we: float, rule: Rule = RESEARCH_15) -> Segments:
    """Coverage of one case's window ``[ws, we]`` (seconds) under ``rule``.

    Readings go through the rule's artifact handling, are restricted to the window by their
    exact time, reduced to one value per time point and then carried forward (with window
    medians first if ``rule.median_min`` is set).
    """
    return coverage_with_values(readings, ws, we, rule)[0]
