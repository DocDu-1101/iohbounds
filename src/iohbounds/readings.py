"""Blood-pressure readings: construction, artifact handling and one value per time point.

A set of readings belongs to one case. Times are in seconds from any origin (for example
seconds since the start of the anaesthesia record); values are mean arterial pressure (MAP)
in mmHg. Each reading has a source, ``"art"`` (invasive arterial line) or ``"cuff"``
(non-invasive cuff), and a flag that says whether MAP was recorded directly or derived from
systolic and diastolic pressure.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

ART = "art"
CUFF = "cuff"
SOURCES = (ART, CUFF)

#: Default plausible range for MAP (mmHg); readings outside it are treated as artifacts.
MAP_LO = 20.0
MAP_HI = 200.0


@dataclass(frozen=True)
class Readings:
    """The blood-pressure readings of one case.

    Attributes
    ----------
    t : float array
        Time of each reading in seconds.
    value : float array
        MAP in mmHg (``nan`` = no usable value).
    source : str array
        ``"art"`` or ``"cuff"`` for each reading.
    direct : bool array
        ``True`` when MAP was recorded directly, ``False`` when it was derived from systolic
        and diastolic pressure. At a time point with both kinds, only direct values are used.
    """

    t: np.ndarray
    value: np.ndarray
    source: np.ndarray
    direct: np.ndarray

    def __len__(self) -> int:
        return int(self.t.size)

    def select(self, mask: np.ndarray) -> "Readings":
        """Return the readings where ``mask`` is true."""
        mask = np.asarray(mask, bool)
        return Readings(self.t[mask], self.value[mask], self.source[mask], self.direct[mask])

    def sorted(self) -> "Readings":
        """Return the readings in time order (stable, so ties keep their input order)."""
        o = np.argsort(self.t, kind="stable")
        return Readings(self.t[o], self.value[o], self.source[o], self.direct[o])


def make_readings(t, value, source=CUFF, direct=True) -> Readings:
    """Build :class:`Readings` from array-likes.

    ``source`` and ``direct`` may be scalars, applied to every reading.

    >>> r = make_readings([0, 60, 120], [70, 64, 80], source="cuff")
    >>> len(r)
    3
    """
    t = np.asarray(t, dtype=float).ravel()
    value = np.asarray(value, dtype=float).ravel()
    if t.shape != value.shape:
        raise ValueError("t and value must have the same length")
    n = t.size
    src = np.asarray(source, dtype=object)
    src = np.full(n, src.item(), dtype=object) if src.ndim == 0 else src.ravel().astype(object)
    drc = np.asarray(direct, dtype=bool)
    drc = np.full(n, bool(drc.item())) if drc.ndim == 0 else drc.ravel()
    if src.shape != (n,) or drc.shape != (n,):
        raise ValueError("source and direct must be scalars or have the length of t")
    bad = ~np.isin(src, SOURCES)
    if bad.any():
        raise ValueError(f"source must be 'art' or 'cuff'; got {sorted(set(src[bad].tolist()))}")
    if np.isnan(t).any():
        raise ValueError("t must not contain nan")
    return Readings(t, value, src, drc)


def map_from_pressures(sbp, dbp) -> np.ndarray:
    """MAP derived from systolic and diastolic pressure, ``(SBP + 2 DBP) / 3``.

    The result is ``nan`` where either value is missing or where SBP is not above DBP.

    >>> map_from_pressures([120, 90], [60, 95]).tolist()
    [80.0, nan]
    """
    s = np.asarray(sbp, dtype=float)
    d = np.asarray(dbp, dtype=float)
    with np.errstate(invalid="ignore"):
        ok = s > d
    return np.where(ok, (s + 2.0 * d) / 3.0, np.nan)


def clean(readings: Readings, lo: float = MAP_LO, hi: float = MAP_HI) -> Readings:
    """Drop readings with a missing MAP or a MAP outside ``[lo, hi]``."""
    v = readings.value
    with np.errstate(invalid="ignore"):
        keep = ~np.isnan(v) & (v >= lo) & (v <= hi)
    return readings.select(keep)


def _by_source(readings: Readings):
    """Indices of each source's readings in time order; readings at the same time are taken in
    order of value, so that the result does not depend on the order of the input."""
    for src in SOURCES:
        idx = np.flatnonzero(readings.source == src)
        if idx.size:
            yield idx[np.lexsort((readings.value[idx], readings.t[idx]))]


def drop_spikes(readings: Readings, max_jump: float, max_gap_s: float = 120.0) -> Readings:
    """Drop isolated spikes: readings that lie more than ``max_jump`` mmHg above both
    neighbours, or more than ``max_jump`` mmHg below both.

    Neighbours are the previous and the next reading of the same source in time order
    (readings at the same time in order of value), and both must lie within ``max_gap_s`` seconds; the first and last reading of a source are
    never spikes. All spikes are found on the input before any is dropped. A step change
    (a new level that persists) is not a spike.

    >>> r = make_readings([0, 60, 120, 180, 240], [80, 80, 140, 80, 30], source="art")
    >>> drop_spikes(r, 40).value.tolist()
    [80.0, 80.0, 80.0, 30.0]
    """
    if not max_jump > 0:
        raise ValueError("max_jump must be positive")
    drop = np.zeros(len(readings), bool)
    for idx in _by_source(readings):
        if idx.size < 3:
            continue
        t, v = readings.t[idx], readings.value[idx]
        prev_ok = (t[1:-1] - t[:-2]) <= max_gap_s
        next_ok = (t[2:] - t[1:-1]) <= max_gap_s
        hi = v[1:-1] - np.maximum(v[:-2], v[2:]) > max_jump
        lo = np.minimum(v[:-2], v[2:]) - v[1:-1] > max_jump
        drop[idx[1:-1]] = prev_ok & next_ok & (hi | lo)
    return readings.select(~drop)


def running_median(readings: Readings, n: int) -> Readings:
    """Replace each value by the median of ``n`` consecutive readings of the same source
    centred on it (``n`` odd), whatever the time between them (readings at the same time are
    taken in order of value). Near the first and last reading the window shrinks
    symmetrically, so those two readings keep their values.

    >>> r = make_readings([0, 60, 120, 180, 240, 300], [80, 80, 50, 80, 80, 50], source="art")
    >>> running_median(r, 3).value.tolist()
    [80.0, 80.0, 80.0, 80.0, 80.0, 50.0]
    """
    if isinstance(n, bool) or int(n) != n or n < 3 or int(n) % 2 == 0:
        raise ValueError("n must be an odd whole number of at least 3")
    n = int(n)
    h = n // 2
    out = readings.value.copy()
    for idx in _by_source(readings):
        v = readings.value[idx]
        m = v.size
        res = np.empty(m)
        if m >= n:
            # full windows, centred on readings h .. m-1-h
            res[h:m - h] = np.median(sliding_window_view(v, n), axis=1)
            edge = [*range(h), *range(m - h, m)]
        else:
            edge = range(m)
        for k in edge:
            w = min(h, k, m - 1 - k)
            res[k] = np.median(v[k - w:k + w + 1])
        out[idx] = res
    return Readings(readings.t, out, readings.source, readings.direct)


def filter_artifacts(readings: Readings, lo: float = MAP_LO, hi: float = MAP_HI,
                     spike_mmhg: float | None = None, spike_gap_s: float = 120.0,
                     median_n: int | None = None) -> Readings:
    """Artifact handling of step 1: :func:`clean`, then optionally :func:`drop_spikes` and
    :func:`running_median`, each source on its own."""
    r = clean(readings, lo, hi)
    if spike_mmhg is not None:
        r = drop_spikes(r, spike_mmhg, spike_gap_s)
    if median_n is not None:
        r = running_median(r, median_n)
    return r


def in_window(readings: Readings, ws: float, we: float) -> Readings:
    """Readings with ``ws <= t <= we`` (both ends included, as in the reference implementation)."""
    return readings.select((readings.t >= ws) & (readings.t <= we))


def collapse(readings: Readings, by_source: bool = True, floor_minute: bool = False) -> Readings:
    """One value per time point (and per source when ``by_source`` is true).

    At each time point, direct MAP values are used when any is present; the value is the
    median of the values used. With ``floor_minute`` the time of each reading is first
    rounded down to a whole minute (``floor(t / 60) * 60``).

    The result is in time order; when ``by_source`` is false the source of a collapsed
    point is that of its first reading.
    """
    r = readings
    if len(r) == 0:
        return r
    t = np.floor(r.t / 60.0) * 60.0 if floor_minute else r.t
    keys = list(zip(r.source.tolist(), t.tolist())) if by_source else [(None, x) for x in t.tolist()]
    groups: dict = {}
    for i, k in enumerate(keys):
        groups.setdefault(k, []).append(i)
    out_t, out_v, out_s, out_d = [], [], [], []
    for (src, tt), idx in groups.items():
        idx = np.asarray(idx)
        use = idx[r.direct[idx]] if r.direct[idx].any() else idx
        out_t.append(tt)
        out_v.append(float(np.median(r.value[use])))
        out_s.append(src if by_source else r.source[idx[0]])
        out_d.append(bool(r.direct[idx].any()))
    res = Readings(np.asarray(out_t, float), np.asarray(out_v, float),
                   np.asarray(out_s, dtype=object), np.asarray(out_d, bool))
    return res.sorted()
