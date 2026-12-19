# API reference

iohbounds 0.3.0. This page is written from the docstrings by `tools/make_api_docs.py`, and a test checks that it is current. The examples in it are run by the test suite from the modules themselves. Everything listed under `iohbounds.<module>` that also appears in `iohbounds.__all__` can be imported from `iohbounds` directly.

## Modules

- [`iohbounds.readings`](#iohboundsreadings)
- [`iohbounds.coverage`](#iohboundscoverage)
- [`iohbounds.exposure`](#iohboundsexposure)
- [`iohbounds.compare`](#iohboundscompare)
- [`iohbounds.describe`](#iohboundsdescribe)
- [`iohbounds.tables`](#iohboundstables)
- [`iohbounds.grid`](#iohboundsgrid)
- [`iohbounds.assumptions`](#iohboundsassumptions)
- [`iohbounds.ladder`](#iohboundsladder)
- [`iohbounds.exact`](#iohboundsexact)
- [`iohbounds.calibrate`](#iohboundscalibrate)
- [`iohbounds.schedules`](#iohboundsschedules)
- [`iohbounds.synth`](#iohboundssynth)
- [`iohbounds.cli`](#iohboundscli)

## iohbounds.readings

Blood-pressure readings: construction, artifact handling and one value per time point.

A set of readings belongs to one case. Times are in seconds from any origin (for example
seconds since the start of the anaesthesia record); values are mean arterial pressure (MAP)
in mmHg. Each reading has a source, `"art"` (invasive arterial line) or `"cuff"`
(non-invasive cuff), and a flag that says whether MAP was recorded directly or derived from
systolic and diastolic pressure.

### class `Readings`

The blood-pressure readings of one case.

**Attributes**

- `t` (float array): Time of each reading in seconds.
- `value` (float array): MAP in mmHg (`nan` = no usable value).
- `source` (str array): `"art"` or `"cuff"` for each reading.
- `direct` (bool array): `True` when MAP was recorded directly, `False` when it was derived from systolic and diastolic pressure. At a time point with both kinds, only direct values are used.

Fields: `t`, `value`, `source`, `direct`.

#### `Readings.select(mask)`

Return the readings where `mask` is true.

#### `Readings.sorted()`

Return the readings in time order (stable, so ties keep their input order).

### `make_readings(t, value, source='cuff', direct=True)`

Build `Readings` from array-likes.

`source` and `direct` may be scalars, applied to every reading.

```python
>>> r = make_readings([0, 60, 120], [70, 64, 80], source="cuff")
>>> len(r)
3
```

### `map_from_pressures(sbp, dbp)`

MAP derived from systolic and diastolic pressure, `(SBP + 2 DBP) / 3`.

The result is `nan` where either value is missing or where SBP is not above DBP.

```python
>>> map_from_pressures([120, 90], [60, 95]).tolist()
[80.0, nan]
```

### `clean(readings, lo=20.0, hi=200.0)`

Drop readings with a missing MAP or a MAP outside `[lo, hi]`.

### `drop_spikes(readings, max_jump, max_gap_s=120.0)`

Drop isolated spikes: readings that lie more than `max_jump` mmHg above both
neighbours, or more than `max_jump` mmHg below both.

Neighbours are the previous and the next reading of the same source in time order
(readings at the same time in order of value), and both must lie within `max_gap_s` seconds; the first and last reading of a source are
never spikes. All spikes are found on the input before any is dropped. A step change
(a new level that persists) is not a spike.

```python
>>> r = make_readings([0, 60, 120, 180, 240], [80, 80, 140, 80, 30], source="art")
>>> drop_spikes(r, 40).value.tolist()
[80.0, 80.0, 80.0, 30.0]
```

### `running_median(readings, n)`

Replace each value by the median of `n` consecutive readings of the same source
centred on it (`n` odd), whatever the time between them (readings at the same time are
taken in order of value). Near the first and last reading the window shrinks
symmetrically, so those two readings keep their values.

```python
>>> r = make_readings([0, 60, 120, 180, 240, 300], [80, 80, 50, 80, 80, 50], source="art")
>>> running_median(r, 3).value.tolist()
[80.0, 80.0, 80.0, 80.0, 80.0, 50.0]
```

### `filter_artifacts(readings, lo=20.0, hi=200.0, spike_mmhg=None, spike_gap_s=120.0, median_n=None)`

Artifact handling of step 1: `clean`, then optionally `drop_spikes` and
`running_median`, each source on its own.

### `in_window(readings, ws, we)`

Readings with `ws <= t <= we` (both ends included, as in the reference implementation).

### `collapse(readings, by_source=True, floor_minute=False)`

One value per time point (and per source when `by_source` is true).

At each time point, direct MAP values are used when any is present; the value is the
median of the values used. With `floor_minute` the time of each reading is first
rounded down to a whole minute (`floor(t / 60) * 60`).

The result is in time order; when `by_source` is false the source of a collapsed
point is that of its first reading.

### `MAP_LO`

`MAP_LO = 20.0`  
Default plausible range for MAP (mmHg); readings outside it are treated as artifacts.

### `MAP_HI`

`MAP_HI = 200.0`

## iohbounds.coverage

Computation rules: which readings are used and how long each one counts.

A *rule* turns the readings of one case into *coverage*: a set of non-overlapping time
segments `[a, b)` (seconds), each carrying one MAP value. Time in the window that no
segment covers is *uncovered*; nothing is known about the pressure there.

A rule fixes three choices, each of which changes the indicator in real data:

* **source** - which readings are used when a case has both arterial and cuff readings:

  - `"case"`: one source for the whole case: arterial if the case has at least
    `art_min` arterial readings in the window, otherwise cuff;
  - `"time"`: at each time point, arterial if an arterial reading exists there,
    otherwise cuff;
  - `"max"`: at each time point, the higher of the two sources.

* **carry_min** - each value counts until the next value, but for at most this many minutes.
* **order** (only with `source="max"`) - `"combine"` merges the sources first and then
  carries the merged series forward; `"separate"` carries each source forward on its own
  and then takes the higher value at every instant.

Artifact handling comes first: readings with a missing MAP or a MAP outside `lo` to `hi`
are dropped and, optionally, isolated spikes are dropped (**spike_mmhg**, **spike_gap_min**)
and each source is smoothed by a running median over **running_median_n** readings (see
`filter_artifacts`). These filters act on the whole record of the
case, before it is restricted to the window, so the arterial count of `source="case"` is
taken after them.

Optionally, **median_min** replaces the arterial series by medians over consecutive windows
of that many minutes (a lower time resolution, as some specifications use). A window starts
at `ws + median_phase_min` and every `median_min` minutes after (a shorter first window
before the phase point is kept); it is *valid* if the arterial record covers at least
`median_obs_min` minutes of it (each arterial reading counting for at most
`median_carry_min` minutes) and its value is the median of the arterial readings inside
it. A valid median covers its own window only and is **not** carried forward. Cuff values
are then combined with the medians (the higher value where both exist) and carried forward,
but a carry stops where a median window begins; a cuff value that loses its whole minute to
a higher median is not carried at all.

### class `Rule`

A computation rule. See the module documentation for the meaning of each field.

Fields: `source` = `'case'`, `carry_min` = `15.0`, `art_min` = `10`, `order` = `'combine'`, `floor_minute` = `False`, `lo` = `20.0`, `hi` = `200.0`, `median_min` = `None`, `median_phase_min` = `0.0`, `median_obs_min` = `4.0`, `median_carry_min` = `2.0`, `name` = `''`, `spike_mmhg` = `None`, `spike_gap_min` = `2.0`, `running_median_n` = `None`.

#### `Rule.describe()`

A methods paragraph that states every choice of this rule (see `iohbounds.describe`).

#### `Rule.to_dict()`

The fields of the rule as a dictionary (for example to store it as JSON next to results).

```python
>>> SPEC_5.to_dict()["carry_min"]
5.0
>>> Rule.from_dict(SPEC_5.to_dict()) == SPEC_5
True
```

#### `Rule.from_dict(d)`

A rule from a dictionary of fields; unknown keys are an error.

### `RESEARCH_15`

`RESEARCH_15 = Rule(name='one source per case, 15-minute carry-forward')`  
Research-style rule: one source per case, 15-minute carry-forward.

### `SPEC_5`

`SPEC_5 = Rule(source='max', carry_min=5.0, name='higher of two sources, combined, 5-minute carry-forward')`  
Approximation of a published specification: higher of two sources, combined before a 5-minute carry-forward.

### `coverage(readings, ws, we, rule=RESEARCH_15)`

Coverage of one case's window `[ws, we]` (seconds) under `rule`.

Readings go through the rule's artifact handling, are restricted to the window by their
exact time, reduced to one value per time point and then carried forward (with window
medians first if `rule.median_min` is set).

### `coverage_with_values(readings, ws, we, rule=RESEARCH_15)`

Coverage under `rule` and the array of values the rule uses (for the lowest value).

### `used_points(readings, ws, we, rule=RESEARCH_15)`

The time points and values a rule uses, before carry-forward.

Readings go through the rule's artifact handling (`prepare`), are restricted to the
window by their exact time and reduced to one value per time point. Returns a list of `(t, v)` array pairs:
one pair, or one per source for `order="separate"`.

### class `Segments`

Coverage of one case: segments `[a[i], b[i])` in seconds with value `v[i]`, sorted and non-overlapping.

Fields: `a`, `b`, `v`.

#### `Segments.empty()`



#### `Segments.covered_seconds()`



### `carry_segments(t, v, ws, we, carry_s)`

Coverage of one series of time points.

Each value at time `t[i]` counts from `max(t[i], ws)` until the earliest of the next
time point, `t[i] + carry_s` and `we`. `t` must be sorted with no repeats.

### `max_overlay(parts)`

Pointwise maximum of several coverages: at every instant, the highest value covering it.

### `window_medians(t, v, ws, we, length_s=300.0, phase_s=0.0, min_obs_s=240.0, carry_s=120.0)`

Valid window medians of one arterial series: arrays `(t0, t1, m)` in seconds.

Windows are cut at `ws`, `ws + phase_s + k * length_s` and `we`. A window is valid if
the series, each reading counting until the next one but at most `carry_s`, covers at
least `min_obs_s` of it and at least one reading falls inside `[t0, t1)`.

```python
>>> import numpy as np
>>> t = np.arange(0, 600, 60.0)
>>> window_medians(t, [75, 75, 55, 55, 75, 70, 70, 70, 70, 70], 0, 600)
(array([  0., 300.]), array([300., 600.]), array([75., 70.]))
```

## iohbounds.exposure

Exposure measures and the three-way classification of a duration-threshold indicator.

From the coverage of one case (see `iohbounds.coverage`) this module counts

* `H`: minutes with MAP below the threshold (default 65 mmHg);
* `U`: minutes of the window that no value covers (unknown);
* the area under the threshold, the time-weighted average, the number of episodes, and more.

A duration-threshold indicator such as "more than 15 cumulative minutes with MAP below
65 mmHg" can then be classified without any assumption about the uncovered time:

* **flagged** whatever happened in the uncovered time, when `H > limit`;
* **not flagged** whatever happened, when `H + U <= limit`;
* **indeterminate** otherwise: the record cannot decide the indicator under this rule.

With `strict=False` the indicator is "at least `limit` minutes" (`H >= limit` flags,
`H + U < limit` does not).

### `exposure(readings, ws, we, rule=RESEARCH_15, theta=65.0, theta2=55.0)`

Exposure of one case's window `[ws, we]` (seconds) under `rule`.

`min_value` is the lowest value the rule uses (after merging readings at the same time).

```python
>>> from iohbounds import make_readings
>>> r = make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80])
>>> e = exposure(r, 0, 2400)                    # 15-minute carry-forward
>>> e.H, e.U, e.classify()
(21.0, 9.0, 'flagged')
```

### class `Exposure`

Exposure of one case under one rule. Durations are in minutes; area in mmHg x minutes.

Fields: `duration`, `covered`, `uncovered`, `minutes_below`, `minutes_below2`, `area_below`, `twa`, `n_episodes`, `longest_episode`, `min_value`, `theta`, `theta2`.

#### `Exposure.H`

Minutes below `theta` (alias of `minutes_below`).

#### `Exposure.U`

Uncovered minutes (alias of `uncovered`).

#### `Exposure.classify(limit=15.0, strict=True)`

Three-way classification of the indicator (see `classify`).

### `classify(H, U, limit=15.0, strict=True)`

Classify a duration-threshold indicator from known low minutes `H` and unknown minutes `U`.

```python
>>> classify(21, 0), classify(3, 12), classify(11, 19)
('flagged', 'not flagged', 'indeterminate')
```

### `summarize(seg, ws, we, theta=65.0, theta2=55.0, min_value=nan)`

Exposure measures from coverage `seg` of the window `[ws, we]` (seconds).

### `THETA`

`THETA = 65.0`

### `THETA2`

`THETA2 = 55.0`

### `LIMIT`

`LIMIT = 15.0`

## iohbounds.compare

Run several computation rules on the same cases and compare the results.

A sensitivity analysis of a duration-threshold indicator asks how the answer moves when the
computation rule changes. `compare_rules` computes the exposure of every case under
every rule; the returned `Comparison` gives, per rule, the number and share of cases
flagged, not flagged and indeterminate, and, for any two rules, the cross-tabulation of
their classes and Cohen's kappa.

Agreement can be measured in three ways (`indeterminate=`):

* `"separate"`: three classes, flagged / not flagged / indeterminate;
* `"not_flagged"`: two classes, with indeterminate cases counted as not flagged, as a
  report of the flagged share alone would count them;
* `"exclude"`: two classes, on the cases that both rules decide.

The package has no table library as a dependency: `Comparison.rows` returns one
dictionary per case and rule (ready for `pandas.DataFrame`), and `Comparison.to_csv`
writes them to a file.

### `compare_rules(cases, rules, limit=15.0, strict=True, theta=65.0, theta2=55.0)`

Exposure and three-way class of every case under every rule.

`cases` is a dictionary `{case_id: (readings, ws, we)}` or a sequence of
`(case_id, readings, ws, we)` tuples (window ends in seconds). `rules` is a dictionary
`{name: Rule}` or a sequence of rules (named by `Rule.name`, else `"rule 1"`, ...).
`limit` and `strict` set the indicator as in `classify`.

```python
>>> from iohbounds import RESEARCH_15, SPEC_5, make_readings
>>> cases = {"a": (make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80]), 0, 2400),
...          "b": (make_readings([0, 600, 1200, 1800], [80, 80, 80, 80]), 0, 2400)}
>>> res = compare_rules(cases, {"research": RESEARCH_15, "spec": SPEC_5})
>>> [(r["rule"], r["flagged"], r["indeterminate"]) for r in res.summary()]
[('research', 1, 0), ('spec', 0, 2)]
>>> res.crosstab("research", "spec").tolist()
[[0, 0, 1], [0, 0, 1], [0, 0, 0]]
```

### class `Comparison`

Exposures and classes of the same cases under several rules (see `compare_rules`).

Fields: `case_ids`, `rule_names`, `rules`, `exposures`, `classes`, `limit`, `strict`.

#### `Comparison.summary()`

Per rule: the number of cases and the number and share flagged, not flagged and indeterminate.

#### `Comparison.crosstab(a, b)`

3 x 3 table of case counts: rows are the classes under rule `a`, columns under rule `b`,
both in the order of `CLASSES` (flagged, not flagged, indeterminate).

#### `Comparison.agreement(a, b, indeterminate='separate')`

Share of cases with the same class under rules `a` and `b`, and Cohen's kappa.

`indeterminate` is `"separate"`, `"not_flagged"` or `"exclude"` (see the module
documentation). Returns a dictionary with `n` (cases compared), `agreement` and `kappa`.

#### `Comparison.rows()`

One dictionary per case and rule: case id, rule name, every exposure field and the class.

For a comparison of assumptions (`compare_assumptions`)
the fields are those of `Bounds`.

#### `Comparison.to_csv(path)`

Write `rows` to a CSV file.

#### `Comparison.format_summary(header='rule')`

The summary as a plain-text table (percentages of all cases); `header` names the first column.

### `cohen_kappa(table)`

Cohen's kappa of a square agreement table (rows: one rater, columns: the other).

Returns `nan` when the table is empty or chance agreement is 1.

```python
>>> cohen_kappa([[20, 5], [10, 15]])
0.4
```

### `CLASSES`

`CLASSES = ('flagged', 'not flagged', 'indeterminate')`  
Class labels in the order used by :meth:`Comparison.crosstab`.

## iohbounds.describe

Methods text for a computation rule, written from the same object that does the computation.

`describe_rule` turns a `Rule` into a paragraph that can go
into the methods section of a paper; `describe_indicator` adds the three-way
classification of a duration-threshold indicator. Because the text is generated from the
rule itself, a reported description cannot drift from the computation that produced the
numbers.

```python
>>> from iohbounds import RESEARCH_15
>>> print(describe_rule(RESEARCH_15))  # doctest: +NORMALIZE_WHITESPACE
Readings with a missing mean arterial pressure (MAP) or a MAP outside 20 to 200 mmHg were
removed as artifacts. Readings were used if their exact time lay within the time window, both
ends included. Several readings of one source at the same time point were reduced to one
value: the median of the directly recorded MAP values, or of the MAP values derived from
systolic and diastolic pressure where none was recorded directly. Each case used one
source for the whole window: the arterial line if the case had at least 10 arterial
readings in the window (counted after artifact removal and before readings at the same
time point were reduced), otherwise the cuff. Each value counted from its time point until
the next time point, for at most 15 minutes and never beyond the end of the window. Time
covered by no value was counted as uncovered; no value was assumed there.
```

### `describe_rule(rule)`

A methods paragraph that states every choice of `rule` (see the module example).

### `describe_indicator(limit=15.0, theta=65.0, strict=True)`

The three-way classification of a duration-threshold indicator, in words.

```python
>>> print(describe_indicator())  # doctest: +NORMALIZE_WHITESPACE
For each case, the minutes covered by a value below 65 mmHg (H) and the uncovered minutes
(U) were counted. A case was classified as flagged if H was more than 15 minutes, as not
flagged if H + U was at most 15 minutes, so that the case would not be flagged even if
every uncovered minute had been below 65 mmHg, and as indeterminate otherwise.
```

## iohbounds.tables

Cases from long-format tables: one row per blood-pressure reading.

Blood-pressure readings exported from an anaesthesia record are commonly a table with one
row per reading: a case identifier, a time, the mean arterial pressure (MAP) and the source
of the reading. This module turns such a table into the cases that `exposure` and
`compare_rules` take, `{case_id: (readings, ws, we)}`, without
any table library: the columns can be lists, NumPy arrays or the columns of a data frame.

* `cases_from_columns` groups columns that are already in memory;
* `read_cases_csv` reads a CSV file of readings and, optionally, a CSV file of time
  windows (one row per case: identifier, start, end).

Times are numbers (seconds by default, see `time_unit`) or ISO 8601 date-times such as
`2026-01-31 08:15:00`; the readings and the windows must use the same kind. Date-times
without a time zone are taken as they are written, so a record that crosses a change of
clock (daylight saving time) needs date-times with an offset, or numeric times. A reading
without a MAP but with systolic and diastolic pressure gets the derived MAP
(`map_from_pressures`) and counts as derived, not direct.

### `read_cases_csv(readings_path, windows_path=None, *, span=False, case='case', time='time', value='map', source='source', direct='direct', sbp='sbp', dbp='dbp', start='start', end='end', time_unit='s', default_source=None, source_map=None, delimiter=',', extra='error')`

Read cases from a CSV file of readings (one row per reading) and, unless `span=True`,
a CSV file of windows (one row per case). Returns `{case_id: (readings, ws, we)}`.

Columns (names can be changed with the keyword arguments):

* `case` - case identifier (text; the same text must appear in the windows file);
* `time` - time of the reading (number in `time_unit`, or ISO 8601 date-time);
* `map` - MAP in mmHg; empty, `NA` and the like count as missing;
* `sbp`, `dbp` (optional) - used for a derived MAP where `map` is missing;
* `source` - `art` or `cuff` (letter case ignored); `source_map` translates other
  labels, for example `{"ABP": "art", "NIBP": "cuff"}`; without this column every
  reading gets `default_source`;
* `direct` (optional) - whether the MAP was recorded directly (`1/0`, `true/false`,
  `yes/no`); without this column a recorded MAP counts as direct;
* windows file: `case`, `start`, `end`.

The file is read row by row; the readings are held in memory as arrays (roughly 100 bytes
per reading).

### `cases_from_columns(case, t, value, source='cuff', direct=True, windows=None, *, span=False, extra='error')`

Group long-format columns into cases: `{case_id: (readings, ws, we)}`.

`case`, `t` (seconds) and `value` (MAP, mmHg; `nan` = missing) have one entry per
reading; `source` (`"art"`/`"cuff"`) and `direct` are scalars or columns.
`windows` maps each case id to `(ws, we)` in seconds. Every case in `windows` is
returned, also when it has no reading (all its time is then uncovered); readings of a
case without a window are an error unless `extra="ignore"`. With `span=True` and no
`windows`, each case's window runs from its first to its last reading.

```python
>>> c = cases_from_columns(["a", "a", "b"], [0, 300, 0], [70, 60, 80], windows={"a": (0, 600), "b": (0, 600)})
>>> {k: (len(r), ws, we) for k, (r, ws, we) in c.items()}
{'a': (2, 0.0, 600.0), 'b': (1, 0.0, 600.0)}
```

### `parse_times(values, unit='s')`

Times in seconds from numbers (in `unit`: `"s"`, `"ms"`, `"min"` or `"h"`) or
from ISO 8601 date-times (seconds since 1970-01-01; date-times without a time zone are
read as UTC, which leaves every difference between times unchanged).

```python
>>> parse_times(["0", "1.5"], unit="min").tolist()
[0.0, 90.0]
>>> parse_times(["2026-01-31 08:00:00", "2026-01-31T08:05:30"]).tolist()
[1769846400.0, 1769846730.0]
```

### `MISSING`

`MISSING = frozenset({'', '.', 'n/a', 'na', 'nan', 'none', 'null'})`  
Strings read as a missing value (compared in lower case, after stripping blanks).

### `TIME_UNITS`

`TIME_UNITS = {'s': 1.0, 'ms': 0.001, 'min': 60.0, 'h': 3600.0}`

## iohbounds.grid

Minute grids: one value per minute of the window, `nan` where nothing was recorded.

A grid holds what was *recorded* in each minute; it does not carry values forward.
Carry-forward is a computation rule (`iohbounds.coverage`) or, on the assumption ladder
(`iohbounds.ladder`), level 1 with `carry > 1`. Minute grids are the input of the
ladder and of `iohbounds.exact`, and the output of the simulated schedules in
`iohbounds.schedules`.

### `minute_grid(readings, ws, we, source=None, lo=20.0, hi=200.0)`

Minute grid of the window `[ws, we)` (seconds).

Minute `k` covers `[ws + 60k, ws + 60(k + 1))`; its value is the median of the
readings in it (after cleaning and, at each time point, using direct MAP values when any
exist). `source` restricts the readings to `"art"` or `"cuff"`; `None` uses both.
The grid has `ceil((we - ws) / 60)` minutes.

```python
>>> from iohbounds import make_readings
>>> minute_grid(make_readings([0, 30, 150], [70, 72, 60]), 0, 240).tolist()
[71.0, nan, 60.0, nan]
```

### `observed_fraction(grid)`

Share of minutes of a grid that hold a recorded value.

## iohbounds.assumptions

Bounds under stated assumptions about the unrecorded time, for many cases at once.

`iohbounds.ladder` works on one minute grid at a time. This module states an assumption
as an object, applies it to cases given as readings and windows (the same cases that
`compare_rules` takes) and compares several assumptions on the same
cases:

* **Level 1** (`Assumption(level=1, carry=c)`): no assumption about unrecorded minutes,
  optionally after carrying each recorded value forward for up to `c` minutes (a
  specification-style rule).
* **Level 2** (`Assumption(level=2, r=r, delta=d)`): mean arterial pressure (MAP) changes by
  at most `r` mmHg per minute in unrecorded minutes and stays within 20 to 200 mmHg; each
  reading is exact (`d = 0`) or known to within `+/- d` mmHg.

Each case is first reduced to a minute grid (`minute_grid`: the median
of the readings in each minute of the window, direct MAP preferred). Under the assumption,
the number of minutes below `theta` lies between `H_min` and `H_max`; the case is
flagged when even `H_min` exceeds the limit, not flagged when even `H_max` does not, and
indeterminate otherwise. The level-2 bounds are exact: both ends are reached by pressure
courses that obey the assumption.

How a rate `r` can be chosen with a guarantee on the error is described in
`iohbounds.calibrate`.

### class `Assumption`

An assumption about the unrecorded minutes (see the module documentation).

**level** is 1 or 2. **carry** (level 1) is the carry-forward limit in minutes, 0 for
none. **r** (level 2) is the largest change in mmHg per minute; **delta** (level 2) the
tolerance of each reading in mmHg. **source** restricts the readings to `"art"` or
`"cuff"` (`None`: both). **name** labels the assumption in tables.

```python
>>> Assumption(level=2, r=3).label
'level 2, r = 3'
```

Fields: `level` = `1`, `carry` = `0`, `r` = `None`, `delta` = `0.0`, `source` = `None`, `name` = `''`.

#### `Assumption.label`

`name` if given, else a short description such as `"level 2, r = 3"`.

#### `Assumption.describe(limit=15.0, theta=65.0, strict=True)`

A methods paragraph for this assumption and the indicator.

```python
>>> print(Assumption(level=2, r=3).describe())  # doctest: +NORMALIZE_WHITESPACE
Readings were reduced to one value per minute of the window (the median of the readings
in that minute, using directly measured MAP where available), from both arterial and
cuff readings. Unrecorded minutes were bounded by assuming that MAP changed by at most 3
mmHg per minute and stayed between 20 and 200 mmHg; where two readings needed a faster
change, the rate of that gap was raised to the smallest value that allowed it. Readings
were taken as exact. A case was flagged when every pressure course allowed by the record
and the assumption had more than 15 minutes with MAP below 65 mmHg, not flagged when none
had, and indeterminate otherwise.
```

### class `Bounds`

Range of the minutes below the threshold that a record and an assumption allow.

**H_min**, **H_max**: smallest and largest possible number of minutes below `theta`;
**minutes**: length of the window in whole minutes; **recorded**: minutes with a reading;
**relaxed**: gaps whose readings needed a faster change than `r` (level 2 with exact
readings; otherwise 0).

Fields: `H_min`, `H_max`, `minutes`, `recorded`, `relaxed` = `0`.

#### `Bounds.classify(limit=15.0, strict=True)`

`"flagged"`, `"not flagged"` or `"indeterminate"`.

```python
>>> Bounds(16, 30, 60, 40).classify(), Bounds(3, 15, 60, 40).classify(), Bounds(10, 20, 60, 40).classify()
('flagged', 'not flagged', 'indeterminate')
```

### `bounds(readings, ws, we, assumption, theta=65.0)`

Bounds of one case (readings in a window `[ws, we)` in seconds) under an assumption.

```python
>>> from iohbounds import make_readings
>>> r = make_readings([0, 600], [75, 75], source="cuff")      # readings at 0 and 10 min
>>> bounds(r, 0, 660, Assumption(level=1))
Bounds(H_min=0, H_max=9, minutes=11, recorded=2, relaxed=0)
>>> bounds(r, 0, 660, Assumption(level=2, r=3))
Bounds(H_min=0, H_max=3, minutes=11, recorded=2, relaxed=0)
```

### `compare_assumptions(cases, assumptions, limit=15.0, strict=True, theta=65.0)`

Bounds and three-way class of every case under every assumption.

`cases` as in `compare_rules`; `assumptions` a dictionary
`{name: Assumption}` or a sequence of assumptions (named by their `label`). The result
is a `Comparison`, so shares, cross-tabulations, Cohen's kappa
and the per-case table work as for rules (its `exposures` hold `Bounds`).

```python
>>> from iohbounds import make_readings
>>> cases = {"a": (make_readings([0, 600, 1200], [60, 60, 60], source="cuff"), 0, 1260)}
>>> res = compare_assumptions(cases, [Assumption(level=1), Assumption(level=2, r=1)])
>>> [(s["rule"], s["flagged"], s["indeterminate"]) for s in res.summary()]
[('level 1', 0, 1), ('level 2, r = 1', 1, 0)]
>>> [(row["rule"], row["H_min"], row["H_max"]) for row in res.rows()]
[('level 1', 3, 21), ('level 2, r = 1', 19, 21)]
```

## iohbounds.ladder

The assumption ladder: what a gappy record can say about a duration-threshold indicator.

A case is a minute grid (see `iohbounds.grid`): one MAP value per minute of the window,
`nan` where nothing was recorded. The indicator is "more than `limit` minutes with MAP
below `theta`". Each rung of the ladder adds one stated assumption about the unrecorded
minutes and returns the range of the number of low minutes that the record and the
assumption allow:

* **Level 1** - no assumption (or, optionally, a specification's carry-forward). The range
  runs from the recorded low minutes to that plus every unrecorded minute.
* **Level 2** - the pressure changes by at most `r` mmHg per minute in the unrecorded
  minutes and stays within `[lo, hi]`. The bounds are exact (sharp) on the grid: both ends
  are attained by trajectories that obey the assumption.
* **Level 3** - the unrecorded minutes follow a Gaussian random walk bridged between the
  neighbouring readings; the result is a probability that the case is flagged.

A decision is three-state: `+1` flagged, `-1` not flagged, `0` indeterminate (the
record and the assumption allow both). Level 2 with `r -> infinity` equals level 1.

### `level1_bounds(v, theta=65.0, carry=0)`

Level 1: range of low minutes with no assumption about unrecorded minutes.

With `carry = c > 1` each recorded value is first carried forward to the next recorded
minute, covering at most `c` minutes including its own (a specification-style rule);
covered minutes count as recorded and the rest stay unknown.

Returns `(H, H + U, H)`: the bounds and, last, the count of a rule that treats unknown
minutes as not low.

```python
>>> import numpy as np
>>> level1_bounds(np.array([60, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 70.0]), carry=5)
(5, 7, 5)
```

### `level2_bounds(v, r, theta=65.0, lo=20.0, hi=200.0)`

Level 2: exact range of low minutes when unrecorded minutes change by at most `r` per minute.

The range is taken over every trajectory that matches each recorded minute, stays in
`[lo, hi]` and changes by at most `r` mmHg per minute inside each gap. The upper
envelope of every gap is itself such a trajectory, and so is the lower one, so both
bounds are attained.

Returns `(Hmin, Hmax, n_relaxed)`, where `n_relaxed` counts gaps whose recorded ends
needed a faster rate than `r`.

```python
>>> import numpy as np
>>> v = np.array([75.0] + [np.nan] * 9 + [75.0])
>>> level2_bounds(v, 2)[:2], level2_bounds(v, 3)[:2]
((0, 0), (0, 3))
```

### `level2_bounds_delta(v, r, delta=0.0, theta=65.0, lo=20.0, hi=200.0)`

Level 2 with a measurement tolerance: each reading `y` is only known to lie in
`[y - delta, y + delta]`.

A recorded minute is certainly low if `y + delta < theta` and possibly low if
`y - delta < theta`; a gap's lower envelope starts from the readings minus `delta` and
its upper envelope from the readings plus `delta`. With `delta = 0` this equals
`level2_bounds`. Returns `(Hmin, Hmax)`. The bounds are attained whenever no gap
needs rate relaxation; see `iohbounds.exact.twopass_bounds` for the whole-record
version.

```python
>>> import numpy as np
>>> level2_bounds_delta(np.array([66.0, np.nan, 66.0]), 1, delta=2)
(0, 3)
```

### `level3_prob(v, sigma, n_sim=1000, theta=65.0, limit=15, lo=20.0, hi=200.0, rng=None, screen_r=None, strict=True)`

Level 3: probability that the case is flagged under a Gaussian random-walk bridge.

Each unrecorded minute follows a random walk with step standard deviation `sigma`,
bridged between the neighbouring recorded minutes (a one-sided walk at the window
edges) and clipped to `[lo, hi]`. Given the record, gaps are independent. A gap that
cannot contain a low minute even under the loose rate bound `screen_r` (default
`8 * sigma`) is skipped. A window with no recorded minute at all is not supported.

### `level3_prob_ou(v, phi, s, mu=None, n_sim=1000, theta=65.0, limit=15, lo=20.0, hi=200.0, rng=None, strict=True)`

Level 3 with a mean-reverting (AR(1) / Ornstein-Uhlenbeck) bridge instead of a random walk.

Unrecorded minutes follow `x_{t+1} = mu + phi (x_t - mu) + e_t` with `e_t ~ N(0, s^2)`,
started at the reading before the gap and conditioned exactly on the reading after it.
`mu` defaults to the median of the case's readings. `0 < phi < 1`.

### `fit_ar1(refs)`

Fit `phi` and the innovation SD `s` of an AR(1) model on deviations from each
reference trace's median (pooled least squares). `refs` is a list of complete minute
traces, for example calibration cases. Returns `(phi, s)`.

### `decide(hmin, hmax, limit=15, strict=True)`

Three-state decision from the range `[hmin, hmax]` of possible low minutes.

`strict=True` is the indicator "more than `limit`"; `False` is "at least `limit`".

```python
>>> decide(16, 20), decide(0, 15), decide(10, 20)
(1, -1, 0)
```

### `decide_prob(p, lam)`

Three-state decision from a probability `p` with confidence level `lam` in `[0.5, 1]`.

### `gap_envelopes(a, b, n, r, lo=20.0, hi=200.0)`

Lower and upper envelopes of the `n` unrecorded minutes of one gap under level 2.

`a` and `b` are the recorded values just before and just after the gap (`None` at
the edge of the window). If the two recorded values themselves need a faster change than
`r`, the rate is raised for this gap to the smallest value that makes it feasible, which
keeps decisions monotone in `r`. Returns `(L, U, r_eff)`.

### `nan_runs(v)`

Yield `(start, end)` (inclusive) of every maximal run of `nan` in `v`.

### `THETA`

`THETA = 65.0`

### `LIMIT`

`LIMIT = 15`

## iohbounds.exact

Exact bounds for the whole record, for any per-minute indicator.

`iohbounds.ladder.level2_bounds` works gap by gap and is exact for the one-sided
indicator "MAP below theta". The functions here cover the general case:

* `dp_bounds` - exact range of `sum_t f(x_t)` for any per-minute indicator `f`
  (for example time *outside* a target range), by dynamic programming over a value grid.
* `interval_bounds` - the cheaper per-minute interval propagation through the gap
  envelopes. Always valid (it contains the exact range); exact for a monotone indicator,
  possibly wider for a two-sided one.
* `twopass_envelopes` / `twopass_bounds` - least and greatest feasible value of
  every minute under a rate bound `r` and a measurement tolerance `delta` (each reading
  is only known to within `+/- delta`), by one forward and one backward pass. For the
  one-sided indicator the counts are exact whenever the constraints are feasible.
* `hybrid_bounds` - as `twopass_bounds`, but a gap whose readings need a faster
  change than `r` gets its own, larger rate first, so the constraints are never
  infeasible and the bounds widen monotonically as `r` and `delta` grow.

All constraints follow the ladder's level 2: the rate bound applies to every step that
touches an unrecorded minute; two adjacent recorded minutes are not constrained.

### `dp_bounds(v, r, f=None, theta=65.0, delta=0.0, lo=20.0, hi=200.0, step=1.0)`

Exact `(min, max)` of `sum_t f(x_t)` over trajectories allowed by the record.

`f` maps an array of values to 0/1 (or small integers); default "below `theta`".
Values run over the grid `lo, lo + step, ..., hi`; `r` must be a multiple of
`step`. With integer readings, integer `r` and `delta` and `step = 1` the grid
result equals the continuous one for a threshold indicator. A recorded minute may take
any grid value within `delta` of its reading. Returns `None` when no trajectory
satisfies the constraints (the per-gap methods relax `r` instead).

```python
>>> import numpy as np
>>> v = np.array([75.0] + [np.nan] * 9 + [75.0])
>>> dp_bounds(v, 3)
(0, 3)
>>> outside = lambda x: (np.asarray(x) < 65) | (np.asarray(x) > 100)
>>> dp_bounds(np.array([99.0, np.nan, np.nan, 99.0]), 2, f=outside)
(0, 2)
```

### `interval_bounds(v, r, f=None, theta=65.0, lo=20.0, hi=200.0)`

Per-minute interval propagation: a gap minute counts as certainly `f = 1` if `f` is 1
on every integer value in its envelope `[L_k, U_k]` and as possibly `f = 1` if on any.

Contains the exact range of `dp_bounds` (on an integer grid); equal to it for the
one-sided indicator.

### `twopass_envelopes(v, r, delta=0.0, lo=20.0, hi=200.0)`

Least and greatest feasible value of every minute under rate `r` and tolerance `delta`.

Returns `(L, U, feasible)`; `feasible` is `False` when no trajectory meets the
constraints (then `L` and `U` are not meaningful).

### `twopass_bounds(v, r, delta=0.0, theta=65.0, lo=20.0, hi=200.0)`

Range of minutes below `theta` from `twopass_envelopes`: `(Hmin, Hmax, feasible)`.

```python
>>> import numpy as np
>>> twopass_bounds(np.array([60.0, np.nan, np.nan, 61.0]), 2)
(4, 4, True)
```

### `hybrid_bounds(v, r, delta=0.0, theta=65.0, lo=20.0, hi=200.0)`

Two-pass bounds after per-gap rate relaxation (never infeasible): `(Hmin, Hmax)`.

A gap whose recorded ends differ by more than `r * (n + 1)` gets the rate
`|b - a| / (n + 1)`, as in `iohbounds.ladder.gap_envelopes`. Readings are not
shifted, so the straight line between them is always feasible.

## iohbounds.calibrate

Choosing a ladder parameter with a finite-sample guarantee (conformal risk control).

Level 2 needs a rate bound `r` and level 3 a confidence level. Instead of guessing, the
parameter can be chosen on *calibration* cases whose full record is known (for example
near-complete arterial records), so that the expected loss on a new, exchangeable case is
at most `alpha` (Angelopoulos et al., conformal risk control). The loss must be bounded
by `B` and non-increasing along the parameter grid, for example "1 if the decision is
wrong, 0 if it is right or indeterminate" along a grid of increasingly cautious settings.

### `crc_choose(loss_matrix, grid, alpha, B=1.0)`

Smallest grid value whose adjusted calibration risk is at most `alpha`.

`loss_matrix[i, j]` is the loss of calibration case `i` at `grid[j]` and must be
non-increasing in `j`. The chosen value satisfies
`n / (n + 1) * mean_loss + B / (n + 1) <= alpha`. Returns `None` when no grid value
qualifies.

```python
>>> import numpy as np
>>> loss = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 0], [1, 0, 0]] * 25)
>>> crc_choose(loss, np.array([1.0, 2.0, 4.0]), alpha=0.3)
2.0
```

## iohbounds.schedules

Recording schedules: turn a complete minute trace into the record a monitor would keep.

These are used to *simulate* intermittent recording on synthetic or near-complete traces,
so that the methods can be studied and calibrated where the truth is known. Every function
takes a complete minute trace `x` (`nan` where the trace itself has no value) and
returns a minute vector of the same length: the value at a kept minute, `nan` elsewhere.
A kept minute whose trace value is missing gives no reading.

### `fixed_interval(x, k, start=0)`

A reading every `k` minutes from minute `start`.

```python
>>> import numpy as np
>>> fixed_interval(np.arange(70.0, 77.0), 3, start=1)
array([nan, 71., nan, nan, 74., nan, nan])
```

### `random_intervals(x, rng, intervals=EXAMPLE_INTERVALS, start=0)`

Readings separated by intervals drawn independently from a discrete distribution.

`intervals` is `(values, probabilities)`; the probabilities are normalised.

### `random_start(k, rng)`

A start minute drawn uniformly from `0 .. k - 1`, as for a monitor started at a random phase.

### `donor_pattern(x, minutes, shift=0)`

Re-use the reading times of another (donor) record: keep minute `m - shift` for every
donor minute `m` (minutes counted from the start of each window).

### `mask(x, kept)`

Minute vector with `x` at the kept minute indices (0-based) and `nan` elsewhere.

```python
>>> import numpy as np
>>> mask(np.array([70.0, 71, 72, 73]), [0, 2, 9])
array([70., nan, 72., nan])
```

### `margin_schedule(x, r_p, delta_p=0.0, max_gap=5, slack=False, theta=65.0, limit=15, noise=0.0, rng=None)`

Margin-based adaptive cuff schedule.

After a reading `y` the next one is due after `floor((y - delta_p - theta) / r_p) + 1`
minutes (1 minute if `y - delta_p < theta`), clipped to `1 .. max_gap`. If the
pressure changes by at most `r_p` per minute, no unrecorded minute can then be below
`theta`, so the running count of low minutes is exact under that assumption.

With `slack=True`, once the low minutes counted so far exceed `limit` (the case is
already flagged) the schedule falls back to `max_gap`. Only past readings are used.

With `noise > 0` each reading is the trace value plus Gaussian noise of that SD, rounded
to whole mmHg (`rng` required). A minute whose trace value is missing gives no reading
and the schedule moves on by one minute.

### `readings_per_hour(v)`

Number of kept minutes per hour of window.

### `EXAMPLE_INTERVALS`

`EXAMPLE_INTERVALS = ((2, 3, 4, 5, 10, 15), (0.1, 0.45, 0.1, 0.25, 0.07, 0.03))`  
An illustrative mixture of cuff intervals (minutes, probabilities). It is invented for examples and is not estimated from any patient data; pass your own where it matters.

## iohbounds.synth

Synthetic intraoperative MAP traces for examples, tests and simulation studies.

The generator is a hand-built model, not fitted to any patient data: a baseline level, a
post-induction dip, a few hypotensive episodes (Poisson in time, each with a fall, a plateau
and a recovery) and AR(1) noise, rounded to whole mmHg. It is meant to produce traces with
realistic *shape* (episodes of a few to tens of minutes, gaps that matter) so that methods
can be studied where the full trace is known.

### `synthetic_case(rng, mu_mean=84.0, sig_range=(1.0, 2.6), abrupt=0.15, ep_rate=0.00909090909090909, T=None, lo=30, hi=160)`

One synthetic minute-by-minute MAP trace (mmHg).

`rng` is a `numpy.random.Generator`. `T` is the length in minutes (default:
uniform on 90..360). `mu_mean` is the mean baseline, `sig_range` the range of the AR(1)
noise SD, `abrupt` the share of episodes with a one-minute fall, `ep_rate` episodes per
minute.

```python
>>> import numpy as np
>>> x = synthetic_case(np.random.default_rng(1), T=120)
>>> x.shape, bool(np.all(x == np.round(x)))
((120,), True)
```

### `minutes_to_readings(v, t0=0.0, source='cuff', offset=0.0)`

Turn a minute vector into `Readings` at `t0 + 60 * minute + offset`
seconds, dropping `nan` minutes, so that simulated records can go through the
computation rules of `iohbounds.coverage` and `iohbounds.exposure`.

### `SCENARIOS`

`SCENARIOS = {'base': {}, 'volatile': {'sig_range': (2.0, 4.0), 'abrupt': 0.4}, 'low_baseline': {'mu_mean': 76}}`  
Parameter sets for :func:`synthetic_case` used in the examples.

## iohbounds.cli

Command-line interface: `iohbounds run`, `bounds`, `describe` and `rules`.

`iohbounds run readings.csv --windows windows.csv` reads the cases (see
`iohbounds.tables.read_cases_csv`), computes every case under every rule given with
`--rule` (default: `RESEARCH_15` and `SPEC_5`), prints the share of cases flagged, not
flagged and indeterminate under each rule and the agreement of every pair of rules, and with
`--out` writes one row per case and rule to a CSV file.

A rule is given as

* a predefined name: `RESEARCH_15` or `SPEC_5`;
* a predefined name with changed fields: `SPEC_5:carry_min=10,floor_minute=true`;
* fields alone, starting from the default rule: `source=max,carry_min=10`;
* a JSON file (`rules.json`) with one object of fields or a list of them; an object may
  name a predefined rule under `"base"`.

`iohbounds bounds readings.csv --windows windows.csv --carry 5 --rate 2` classifies every
case under stated assumptions about the unrecorded minutes (see `iohbounds.assumptions`):
level 1 without carry-forward, level 1 with each `--carry` limit, and level 2 with each
`--rate`.

`iohbounds describe` prints the methods text of the rules and of the indicator;
`iohbounds rules` lists the predefined rules and the fields a rule has.

### `main(argv=None, out=None)`

Run the command line; returns the exit status (0 on success, 1 on a data error).

### `parse_rules(spec)`

The `(label, rule)` pairs that one `--rule` argument stands for.
