"""Cases from long-format tables: one row per blood-pressure reading.

Blood-pressure readings exported from an anaesthesia record are commonly a table with one
row per reading: a case identifier, a time, the mean arterial pressure (MAP) and the source
of the reading. This module turns such a table into the cases that :func:`~iohbounds.exposure.exposure` and
:func:`~iohbounds.compare.compare_rules` take, ``{case_id: (readings, ws, we)}``, without
any table library: the columns can be lists, NumPy arrays or the columns of a data frame.

* :func:`cases_from_columns` groups columns that are already in memory;
* :func:`read_cases_csv` reads a CSV file of readings and, optionally, a CSV file of time
  windows (one row per case: identifier, start, end).

Times are numbers (seconds by default, see ``time_unit``) or ISO 8601 date-times such as
``2026-01-31 08:15:00``; the readings and the windows must use the same kind. Date-times
without a time zone are taken as they are written, so a record that crosses a change of
clock (daylight saving time) needs date-times with an offset, or numeric times. A reading
without a MAP but with systolic and diastolic pressure gets the derived MAP
(:func:`~iohbounds.readings.map_from_pressures`) and counts as derived, not direct.
"""
from __future__ import annotations

import csv
import sys
from array import array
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


class _TimeParser:
    """Parses one time at a time; the first value decides the kind (number or date-time)."""

    def __init__(self, unit: str = "s"):
        if unit not in TIME_UNITS:
            raise ValueError(f"time unit must be one of {sorted(TIME_UNITS)}")
        self.factor = TIME_UNITS[unit]
        self.kind = None                     # "number", "naive" or "aware"

    @staticmethod
    def _datetime(v: str, where: str) -> datetime:
        try:
            return datetime.fromisoformat(v[:-1] + "+00:00" if v.endswith("Z") else v)
        except ValueError:
            raise ValueError(f"{where}time {v!r} is neither a number nor an ISO 8601 date-time") from None

    def __call__(self, value, where: str = "") -> float:
        v = str(value).strip()
        if self.kind is None:
            try:
                x = float(v)
            except ValueError:
                d = self._datetime(v, where)
                self.kind = "aware" if d.tzinfo is not None else "naive"
            else:
                self.kind = "number"
                return x * self.factor
        elif self.kind == "number":
            try:
                return float(v) * self.factor
            except ValueError:
                raise ValueError(f"{where}time {v!r} is not a number, unlike the times before it") from None
        else:
            d = self._datetime(v, where)
            if (d.tzinfo is not None) != (self.kind == "aware"):
                raise ValueError(f"{where}times mix date-times with and without a time zone")
        return (d if d.tzinfo is not None else d.replace(tzinfo=timezone.utc)).timestamp()


def _parse_times(values, unit: str = "s"):
    """Times in seconds and their kind: ``"number"``, ``"naive"`` or ``"aware"`` date-times."""
    parse = _TimeParser(unit)
    out = np.array([parse(v, f"value {i + 1}: ") for i, v in enumerate(values)], dtype=float)
    return out, parse.kind or "number"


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
    # rows of each case, in input order (a stable sort of case codes keeps memory low)
    codes: dict = {}
    code = np.fromiter((codes.setdefault(cid, len(codes)) for cid in ids.tolist()), dtype=np.int64, count=n)
    order = np.argsort(code, kind="stable")
    cuts = np.searchsorted(code[order], np.arange(len(codes) + 1))
    groups = {cid: order[cuts[k]:cuts[k + 1]] for cid, k in codes.items()}
    none = np.zeros(0, dtype=np.int64)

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
        out[cid] = (readings(groups.get(cid, none)), ws, we)
    return out


def _open_csv(path, delimiter: str):
    """Open a CSV file; returns the file, the row reader and the column index by name."""
    fh = open(path, newline="", encoding="utf-8-sig")
    rd = csv.reader(fh, delimiter=delimiter)
    try:
        header = [h.strip() for h in next(rd)]
    except StopIteration:
        fh.close()
        raise ValueError(f"{path}: the file is empty") from None
    return fh, rd, {h: i for i, h in enumerate(header)}


def _need(cols, col, path):
    if col not in cols:
        raise ValueError(f"{path}: no column {col!r} (columns: {', '.join(cols)})")


def _number(s: str, what: str, line: int, path) -> float:
    s = s.strip()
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

    The file is read row by row; the readings are held in memory as arrays (roughly 100 bytes
    per reading).
    """
    smap = {str(k).strip(): str(v).strip() for k, v in (source_map or {}).items()}
    fh, rd, cols = _open_csv(readings_path, delimiter)
    with fh:
        for col in (case, time):
            _need(cols, col, readings_path)
        i_case, i_time = cols[case], cols[time]
        i_map, i_sbp, i_dbp = cols.get(value), cols.get(sbp), cols.get(dbp)
        i_src, i_dir = cols.get(source), cols.get(direct)
        has_bp = i_sbp is not None and i_dbp is not None
        if i_map is None and not has_bp:
            raise ValueError(f"{readings_path}: no column {value!r} and no columns {sbp!r} and {dbp!r}")
        if i_src is None:
            if default_source is None:
                raise ValueError(f"{readings_path}: no column {source!r}; give default_source "
                                 "('art' or 'cuff'; --source on the command line)")
            if str(default_source).lower() not in (ART, CUFF):
                raise ValueError("default_source must be 'art' or 'cuff'")
        labels = {ART: ART, CUFF: CUFF}            # label as written -> "art" / "cuff"
        parse = _TimeParser(time_unit)
        ids, srcs = [], []
        times, vals, drcs = array("d"), array("d"), bytearray()
        nan = float("nan")
        for line, row in enumerate(rd, start=2):
            if not row:
                continue
            m = len(row)
            cid = row[i_case].strip() if i_case < m else ""
            if not cid:
                raise ValueError(f"{readings_path}, line {line}: missing case identifier")
            ts = row[i_time].strip() if i_time < m else ""
            if not ts:
                raise ValueError(f"{readings_path}, line {line}: missing time")
            v = _number(row[i_map], "MAP", line, readings_path) if i_map is not None and i_map < m else nan
            d = True
            if v != v:                               # no MAP: derive it from SBP and DBP if both are there
                if has_bp and i_sbp < m and i_dbp < m:
                    s_ = _number(row[i_sbp], "SBP", line, readings_path)
                    d_ = _number(row[i_dbp], "DBP", line, readings_path)
                    if s_ == s_ and d_ == d_:
                        v, d = float(map_from_pressures(s_, d_)), False
            elif i_dir is not None:
                f = row[i_dir].strip().lower() if i_dir < m else ""
                if f in _TRUE:
                    d = True
                elif f in _FALSE:
                    d = False
                else:
                    raise ValueError(f"{readings_path}, line {line}: direct must be 1/0, true/false or yes/no")
            if i_src is not None:
                raw = row[i_src] if i_src < m else ""
                s = labels.get(raw)
                if s is None:
                    key = raw.strip()
                    s = smap.get(key, key).lower()
                    if s not in (ART, CUFF):
                        raise ValueError(f"{readings_path}, line {line}: source {key!r} is not 'art' or 'cuff' "
                                         "(translate labels with source_map; --source-map on the command line)")
                    s = labels[raw] = ART if s == ART else CUFF
            else:
                s = ART if str(default_source).lower() == ART else CUFF
            ids.append(sys.intern(cid))
            times.append(parse(ts, f"{readings_path}, line {line}: "))
            vals.append(v)
            srcs.append(s)
            drcs.append(d)
    kind = parse.kind
    windows = None
    if windows_path is not None:
        wfh, wrd, wcols = _open_csv(windows_path, delimiter)
        with wfh:
            for col in (case, start, end):
                _need(wcols, col, windows_path)
            wparse = _TimeParser(time_unit)
            windows = {}
            for line, row in enumerate(wrd, start=2):
                if not row:
                    continue
                cell = [row[wcols[c]].strip() if wcols[c] < len(row) else "" for c in (case, start, end)]
                if not cell[0]:
                    raise ValueError(f"{windows_path}, line {line}: missing case identifier")
                if cell[0] in windows:
                    raise ValueError(f"{windows_path}, line {line}: case {cell[0]!r} appears more than once")
                where = f"{windows_path}, line {line}: "
                windows[cell[0]] = (wparse(cell[1], where), wparse(cell[2], where))
        if kind is not None and wparse.kind is not None and wparse.kind != kind:
            raise ValueError(f"times in {readings_path} are {_KINDS[kind]} but times in {windows_path} "
                             f"are {_KINDS[wparse.kind]}; both files must use the same kind")
    return cases_from_columns(ids, np.frombuffer(times, dtype=float) if len(times) else np.zeros(0),
                              np.frombuffer(vals, dtype=float) if len(vals) else np.zeros(0),
                              np.array(srcs, dtype=object), np.frombuffer(drcs, dtype=bool) if len(drcs) else
                              np.zeros(0, dtype=bool), windows, span=span, extra=extra)


__all__ = ["MISSING", "TIME_UNITS", "parse_times", "cases_from_columns", "read_cases_csv"]
