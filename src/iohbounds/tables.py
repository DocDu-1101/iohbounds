"""Cases from long-format tables: one row per blood-pressure reading.

Most anaesthesia information systems can export a table with one row per reading: a case
identifier, a time, the mean arterial pressure (MAP) and the source of the reading. This
module turns such a table into the cases that :func:`~iohbounds.exposure.exposure` and
:func:`~iohbounds.compare.compare_rules` take, ``{case_id: (readings, ws, we)}``, without
any table library: the columns can be lists, NumPy arrays or the columns of a data frame.

* :func:`cases_from_columns` groups columns that are already in memory;
* :func:`read_cases_csv` reads a CSV file of readings and, optionally, a CSV file of time
  windows (one row per case: identifier, start, end).

Times are numbers (seconds by default, see ``time_unit``) or ISO 8601 date-times such as
``2026-01-31 08:15:00``; the readings and the windows must use the same kind. A reading
without a MAP but with systolic and diastolic pressure gets the derived MAP
(:func:`~iohbounds.readings.map_from_pressures`) and counts as derived, not direct.
"""
from __future__ import annotations

import csv
from datetime import datetime, timezone

import numpy as np

from .readings import ART, CUFF, Readings, make_readings, map_from_pressures

#: Strings read as a missing value (compared in lower case, after stripping blanks).
MISSING = frozenset({"", "na", "n/a", "nan", "null", "none", "."})
TIME_UNITS = {"s": 1.0, "ms": 0.001, "min": 60.0, "h": 3600.0}
_KINDS = {"number": "numbers", "naive": "date-times without a time zone",
          "aware": "date-times with a time zone"}
_TRUE = frozenset({"1", "true", "t", "yes", "y"})
_FALSE = frozenset({"0", "false", "f", "no", "n"})


def _parse_times(values, unit: str = "s"):
    """Times in seconds and their kind: ``"number"``, ``"naive"`` or ``"aware"`` date-times."""
    if unit not in TIME_UNITS:
        raise ValueError(f"time unit must be one of {sorted(TIME_UNITS)}")
    vals = [str(v).strip() for v in values]
    try:
        return np.array([float(v) for v in vals], dtype=float) * TIME_UNITS[unit], "number"
    except ValueError:
        pass
    out = np.empty(len(vals))
    aware = None
    for i, v in enumerate(vals):
        try:
            d = datetime.fromisoformat(v[:-1] + "+00:00" if v.endswith("Z") else v)
        except ValueError:
            raise ValueError(f"time {v!r} (value {i + 1}) is neither a number nor an ISO 8601 "
                             "date-time") from None
        a = d.tzinfo is not None
        if aware is None:
            aware = a
        elif aware != a:
            raise ValueError("times mix date-times with and without a time zone")
        out[i] = (d if a else d.replace(tzinfo=timezone.utc)).timestamp()
    return out, ("aware" if aware else "naive")


def parse_times(values, unit: str = "s") -> np.ndarray:
    """Times in seconds from numbers (in ``unit``: ``"s"``, ``"ms"``, ``"min"`` or ``"h"``) or
    from ISO 8601 date-times (seconds since 1970-01-01; date-times without a time zone are
    read as UTC, which leaves every difference between times unchanged).

    >>> parse_times(["0", "1.5"], unit="min").tolist()
    [0.0, 90.0]
    >>> parse_times(["2026-01-31 08:00:00", "2026-01-31T08:05:30"]).tolist()
    [1769846400.0, 1769846730.0]
    """
    return _parse_times(values, unit)[0]


def cases_from_columns(case, t, value, source=CUFF, direct=True, windows=None, *, span: bool = False,
                       extra: str = "error") -> dict:
    """Group long-format columns into cases: ``{case_id: (readings, ws, we)}``.

    ``case``, ``t`` (seconds) and ``value`` (MAP, mmHg; ``nan`` = missing) have one entry per
    reading; ``source`` (``"art"``/``"cuff"``) and ``direct`` are scalars or columns.
    ``windows`` maps each case id to ``(ws, we)`` in seconds. Every case in ``windows`` is
    returned, also when it has no reading (all its time is then uncovered); readings of a
    case without a window are an error unless ``extra="ignore"``. With ``span=True`` and no
    ``windows``, each case's window runs from its first to its last reading.

    >>> c = cases_from_columns(["a", "a", "b"], [0, 300, 0], [70, 60, 80], windows={"a": (0, 600), "b": (0, 600)})
    >>> {k: (len(r), ws, we) for k, (r, ws, we) in c.items()}
    {'a': (2, 0.0, 600.0), 'b': (1, 0.0, 600.0)}
    """
    if extra not in ("error", "ignore"):
        raise ValueError("extra must be 'error' or 'ignore'")
    if (windows is None) == (not span):
        raise ValueError("give either windows or span=True")
    ids = np.asarray(case, dtype=object).ravel()
    t = np.asarray(t, dtype=float).ravel()
    value = np.asarray(value, dtype=float).ravel()
    n = ids.size
    if t.size != n or value.size != n:
        raise ValueError("case, t and value must have the same length")
    src = np.asarray(source, dtype=object)
    src = np.full(n, src.item(), dtype=object) if src.ndim == 0 else src.ravel()
    drc = np.asarray(direct, dtype=bool)
    drc = np.full(n, bool(drc.item())) if drc.ndim == 0 else drc.ravel()
    if src.size != n or drc.size != n:
        raise ValueError("source and direct must be scalars or have one entry per reading")
    groups: dict = {}
    for i, cid in enumerate(ids.tolist()):
        groups.setdefault(cid, []).append(i)

    def readings(idx) -> Readings:
        idx = np.asarray(idx, dtype=int)
        return make_readings(t[idx], value[idx], src[idx], drc[idx])

    out = {}
    if span:
        for cid, idx in groups.items():
            ws, we = float(t[idx].min()), float(t[idx].max())
            if not we > ws:
                raise ValueError(f"case {cid!r}: with span=True a case needs readings at two different times")
            out[cid] = (readings(idx), ws, we)
        return out
    wins = dict(windows)
    missing = [cid for cid in groups if cid not in wins]
    if missing and extra == "error":
        raise ValueError(f"{len(missing)} case(s) have readings but no window, for example {missing[:5]}")
    for cid, w in wins.items():
        ws, we = (float(x) for x in w)
        if not we > ws:
            raise ValueError(f"case {cid!r}: the window must end after it starts")
        out[cid] = (readings(groups.get(cid, [])), ws, we)
    return out


def _read_csv(path, delimiter: str):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh, delimiter=delimiter)
        if rd.fieldnames is None:
            raise ValueError(f"{path}: the file is empty")
        header = [h.strip() for h in rd.fieldnames]
        rd.fieldnames = header
        rows = list(rd)
    return header, rows


def _need(header, col, path):
    if col not in header:
        raise ValueError(f"{path}: no column {col!r} (columns: {', '.join(header)})")


def _number(s: str, what: str, line: int, path) -> float:
    s = (s or "").strip()
    if s.lower() in MISSING:
        return float("nan")
    try:
        return float(s)
    except ValueError:
        raise ValueError(f"{path}, line {line}: {what} {s!r} is not a number") from None


def read_cases_csv(readings_path, windows_path=None, *, span: bool = False, case: str = "case",
                   time: str = "time", value: str = "map", source: str = "source",
                   direct: str = "direct", sbp: str = "sbp", dbp: str = "dbp", start: str = "start",
                   end: str = "end", time_unit: str = "s", default_source: str | None = None,
                   source_map: dict | None = None, delimiter: str = ",", extra: str = "error") -> dict:
    """Read cases from a CSV file of readings (one row per reading) and, unless ``span=True``,
    a CSV file of windows (one row per case). Returns ``{case_id: (readings, ws, we)}``.

    Columns (names can be changed with the keyword arguments):

    * ``case`` - case identifier (text; the same text must appear in the windows file);
    * ``time`` - time of the reading (number in ``time_unit``, or ISO 8601 date-time);
    * ``map`` - MAP in mmHg; empty, ``NA`` and the like count as missing;
    * ``sbp``, ``dbp`` (optional) - used for a derived MAP where ``map`` is missing;
    * ``source`` - ``art`` or ``cuff`` (letter case ignored); ``source_map`` translates other
      labels, for example ``{"ABP": "art", "NIBP": "cuff"}``; without this column every
      reading gets ``default_source``;
    * ``direct`` (optional) - whether the MAP was recorded directly (``1/0``, ``true/false``,
      ``yes/no``); without this column a recorded MAP counts as direct;
    * windows file: ``case``, ``start``, ``end``.
    """
    header, rows = _read_csv(readings_path, delimiter)
    for col in (case, time):
        _need(header, col, readings_path)
    has_map, has_bp = value in header, sbp in header and dbp in header
    if not (has_map or has_bp):
        raise ValueError(f"{readings_path}: no column {value!r} and no columns {sbp!r} and {dbp!r}")
    if source not in header and default_source is None:
        raise ValueError(f"{readings_path}: no column {source!r}; give default_source ('art' or 'cuff')")
    smap = {str(k).strip(): str(v).strip() for k, v in (source_map or {}).items()}
    ids, times, vals, srcs, drcs = [], [], [], [], []
    for k, row in enumerate(rows):
        line = k + 2
        cid = (row.get(case) or "").strip()
        if not cid:
            raise ValueError(f"{readings_path}, line {line}: missing case identifier")
        ts = (row.get(time) or "").strip()
        if not ts:
            raise ValueError(f"{readings_path}, line {line}: missing time")
        v = _number(row.get(value), "MAP", line, readings_path) if has_map else float("nan")
        d = True
        s_ = _number(row.get(sbp), "SBP", line, readings_path) if has_bp else float("nan")
        d_ = _number(row.get(dbp), "DBP", line, readings_path) if has_bp else float("nan")
        if np.isnan(v) and not (np.isnan(s_) or np.isnan(d_)):
            v, d = float(map_from_pressures(s_, d_)), False
        elif direct in header and not np.isnan(v):
            f = (row.get(direct) or "").strip().lower()
            if f in _TRUE:
                d = True
            elif f in _FALSE:
                d = False
            else:
                raise ValueError(f"{readings_path}, line {line}: direct must be 1/0, true/false or yes/no")
        if source in header:
            s = (row.get(source) or "").strip()
            s = smap.get(s, s).lower()
        else:
            s = str(default_source).lower()
        if s not in (ART, CUFF):
            raise ValueError(f"{readings_path}, line {line}: source {s!r} is not 'art' or 'cuff' "
                             "(use source_map to translate labels)")
        ids.append(cid)
        times.append(ts)
        vals.append(v)
        srcs.append(s)
        drcs.append(d)
    t, kind = _parse_times(times, time_unit)
    windows = None
    if windows_path is not None:
        wh, wrows = _read_csv(windows_path, delimiter)
        for col in (case, start, end):
            _need(wh, col, windows_path)
        wid = [(r.get(case) or "").strip() for r in wrows]
        if any(not x for x in wid):
            raise ValueError(f"{windows_path}: missing case identifier")
        if len(set(wid)) != len(wid):
            raise ValueError(f"{windows_path}: a case appears more than once")
        bounds, wkind = _parse_times([(r.get(start) or "").strip() for r in wrows] +
                                     [(r.get(end) or "").strip() for r in wrows], time_unit)
        if times and wrows and wkind != kind:
            raise ValueError(f"times in {readings_path} are {_KINDS[kind]} but times in {windows_path} "
                             f"are {_KINDS[wkind]}; both files must use the same kind")
        windows = {c: (bounds[i], bounds[len(wid) + i]) for i, c in enumerate(wid)}
    return cases_from_columns(ids, t, vals, np.array(srcs, dtype=object), np.array(drcs, dtype=bool),
                              windows, span=span, extra=extra)


__all__ = ["MISSING", "TIME_UNITS", "parse_times", "cases_from_columns", "read_cases_csv"]
