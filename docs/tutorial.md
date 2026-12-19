# Tutorial

This tutorial walks through the main functions of `iohbounds` with small made-up records.
Every example is run by the test suite (`pytest` collects the `>>>` lines of this file), so the
outputs shown here are the outputs of the current version. Times are in seconds and pressures
in mmHg; the package contains no patient data.

## 1. Readings of one case

A case is a set of readings: a time, a mean arterial pressure (MAP), a source (`"art"` for an
arterial line, `"cuff"` for a non-invasive cuff) and whether MAP was recorded directly or
derived from systolic and diastolic pressure.

```python
>>> from iohbounds import make_readings, map_from_pressures
>>> r = make_readings([0, 60, 120, 600, 660], [70, 62, 61, 66, 72],
...                   source=["art", "art", "art", "cuff", "cuff"])
>>> len(r)
5
>>> map_from_pressures([120, 90], [60, 95]).tolist()    # (SBP + 2 DBP) / 3; nan if SBP <= DBP
[80.0, nan]

```

Readings from a table (a CSV file, a database query, a `pandas` data frame) go in as arrays,
one call per case.

## 2. Exposure under a rule

`exposure` computes the measures of one case for a window `[ws, we]` under a computation
rule. `RESEARCH_15` uses one source for the whole case (arterial if the window has at least
10 arterial readings, otherwise cuff) and carries each value forward for up to 15 minutes.

```python
>>> from iohbounds import RESEARCH_15, SPEC_5, exposure
>>> e = exposure(r, 0, 900, RESEARCH_15)
>>> e.H, e.U, e.classify()
(0.0, 10.0, 'not flagged')

```

Only three arterial readings fall in the window, so the rule uses the cuff: 66 mmHg at minute 10
and 72 mmHg at minute 11 cover minutes 10 to 15, and minutes 0 to 10 are uncovered (U = 10).
No minute is known to be below 65 mmHg (H = 0), and even if all 10 uncovered minutes were low,
H + U = 10 would not exceed 15, so the case is *not flagged* whatever happened in the gap.

`SPEC_5` takes the higher of the two sources at each time point and carries each value forward
for up to 5 minutes:

```python
>>> e = exposure(r, 0, 900, SPEC_5)
>>> e.H, e.U, e.area_below, e.n_episodes, e.min_value
(6.0, 3.0, 23.0, 1, 61.0)

```

62 mmHg covers minute 1 to 2 and 61 mmHg covers minutes 2 to 7, so H = 6; minutes 7 to 10 are
uncovered. The area below 65 mmHg is 3 x 1 + 4 x 5 = 23 mmHg x min.

## 3. Your own rule

Every choice is a field of `Rule` (see the README and `help(iohbounds.Rule)`):

```python
>>> from iohbounds import Rule
>>> mine = Rule(source="time", carry_min=10, name="arterial where present, 10-min carry-forward")
>>> e = exposure(r, 0, 900, mine)
>>> e.H, e.U, e.classify()
(9.0, 0.0, 'not flagged')
>>> e.classify(limit=5)
'flagged'

```

`classify` reads the indicator as "more than `limit` minutes"; `strict=False` reads it as "at
least `limit` minutes".

## 4. Artifacts

Readings outside 20 to 200 mmHg are always dropped (`lo`, `hi`). Two further steps are
optional: dropping isolated spikes (`spike_mmhg`, `spike_gap_min`) and smoothing each source by
a running median over a number of readings (`running_median_n`).

```python
>>> art = make_readings([60 * i for i in range(20)], [75] * 8 + [40] + [75] * 11, source="art")
>>> exposure(art, 0, 1200, RESEARCH_15).H                 # one reading of 40 counts for 1 minute
1.0
>>> exposure(art, 0, 1200, Rule(spike_mmhg=25)).H         # 40 lies 35 mmHg below both neighbours
0.0
>>> exposure(art, 0, 1200, Rule(running_median_n=5)).H    # median of 75, 75, 40, 75, 75
0.0

```

These filters act on the whole record of the case before it is cut to the window.

## 5. Several rules on many cases

`compare_rules` runs every rule on every case. Cases are given as `{case_id: (readings, ws, we)}`.

```python
>>> from iohbounds import compare_rules
>>> def cuff(minutes, values):
...     return make_readings([60 * m for m in minutes], values, source="cuff")
>>> cases = {
...     "a": (cuff([0, 3, 6, 30, 35], [60, 60, 60, 80, 80]), 0, 2400),
...     "b": (cuff([0, 10, 20, 30], [80, 80, 80, 80]), 0, 2400),
...     "c": (cuff(range(0, 40, 3), [60] * 14), 0, 2400),
... }
>>> res = compare_rules(cases, {"research": RESEARCH_15, "spec": SPEC_5})
>>> print(res.format_summary())
rule           n   flagged  not flagged  indeterminate
research       3     66.7%        33.3%           0.0%
spec           3     33.3%         0.0%          66.7%
>>> res.crosstab("research", "spec").tolist()    # rows: research; columns: spec
[[1, 0, 1], [0, 0, 1], [0, 0, 0]]

```

The rows and columns of the cross-tabulation are flagged, not flagged and indeterminate.
Agreement between two rules can treat indeterminate cases in three ways:

```python
>>> res.agreement("research", "spec")                      # three classes
{'n': 3, 'agreement': 0.3333333333333333, 'kappa': 0.142857142857, 'indeterminate': 'separate'}
>>> res.agreement("research", "spec", "not_flagged")       # as a flagged share alone would count them
{'n': 3, 'agreement': 0.6666666666666666, 'kappa': 0.4, 'indeterminate': 'not_flagged'}
>>> res.agreement("research", "spec", "exclude")["n"]      # only cases both rules decide
1

```

`res.rows()` gives one dictionary per case and rule (all exposure fields and the class), ready
for `pandas.DataFrame(res.rows())`; `res.to_csv("out.csv")` writes them to a file.

## 6. Methods text and saving a rule

A rule can write its own methods paragraph, and it can be stored as JSON next to the results
and loaded again:

```python
>>> print(SPEC_5.describe())  # doctest: +NORMALIZE_WHITESPACE
Readings with a missing mean arterial pressure (MAP) or a MAP outside 20 to 200 mmHg were
removed as artifacts. Readings were used if their exact time lay within the time window, both
ends included. Several readings of one source at the same time point were reduced to one
value: the median of the directly recorded MAP values, or of the MAP values derived from
systolic and diastolic pressure where none was recorded directly. At each time point, the
higher of the arterial and cuff values was used. Each value counted from its time point until
the next time point, for at most 5 minutes and never beyond the end of the window. Time
covered by no value was counted as uncovered; no value was assumed there.
>>> import json
>>> text = json.dumps(SPEC_5.to_dict())
>>> Rule.from_dict(json.loads(text)) == SPEC_5
True

```

`iohbounds.describe_indicator(limit, theta)` adds the three-way classification in words. For
tables with one row per reading and for the command line, see
[command_line.md](command_line.md).

## 7. Simulation: what a rule gets wrong

Where the full trace is known, the class a rule assigns can be compared with the truth.
`iohbounds.synth` generates synthetic minute-by-minute traces and `iohbounds.schedules` turns a
trace into the record a monitor would keep:

```python
>>> import numpy as np
>>> from iohbounds import schedules, synth
>>> rng = np.random.default_rng(1)
>>> x = synth.synthetic_case(rng, T=120)            # the "truth", one value per minute
>>> rec = schedules.fixed_interval(x, 5)            # a cuff reading every 5 minutes
>>> r5 = synth.minutes_to_readings(rec)
>>> e = exposure(r5, 0, 60 * x.size, SPEC_5)
>>> bool(e.U == 0)                                  # 5-minute readings and 5-minute carry leave no gap
True

```

`examples/quickstart.py` does this for 1,000 synthetic cases with irregular cuff intervals and
reports, per rule, the share of cases flagged, indeterminate and decided but wrong.

## 8. Bounds under stated assumptions

The three-way class of sections 2 to 5 assumes nothing about uncovered time. An assumption
about how fast the pressure can change narrows the range of possible minutes below the
threshold, and may decide cases that the record alone cannot. `iohbounds.assumptions` states
such an assumption as an object (level 1: no assumption, optionally after a carry-forward;
level 2: at most `r` mmHg per minute in unrecorded minutes) and works on the same cases as
`compare_rules`. Each case is first reduced to one value per minute.

```python
>>> from iohbounds import Assumption, bounds, compare_assumptions
>>> r3 = make_readings([0, 600, 1200], [60, 60, 60], source="cuff")   # 0, 10 and 20 min
>>> bounds(r3, 0, 1260, Assumption(level=1))
Bounds(H_min=3, H_max=21, minutes=21, recorded=3, relaxed=0)
>>> b = bounds(r3, 0, 1260, Assumption(level=2, r=1))
>>> b.H_min, b.H_max, b.classify()
(19, 21, 'flagged')

```

With no assumption the 18 unrecorded minutes may or may not be low, so the case is
indeterminate. If MAP changes by at most 1 mmHg per minute, a minute can only reach 65 mmHg
5 minutes after a reading of 60, so at least 19 of the 21 minutes are low. The bounds are
exact: both ends are reached by pressure courses that obey the assumption. Where two readings
need a faster change than `r`, that gap's rate is raised just enough (counted in `relaxed`).
`Assumption.describe()` writes the methods paragraph, and `compare_assumptions` returns the
same kind of comparison as `compare_rules` (shares, cross-tabulations, kappa, one row per
case). On the command line: `iohbounds bounds readings.csv --windows windows.csv --carry 5
--rate 2`.

A faster rate is a weaker assumption and decides fewer cases; a slower one decides more but
can be wrong. `crc_choose` picks the rate by conformal risk control: on calibration cases
whose full trace is known, the loss of each case at each rate (here 1 for a wrong decision,
0 for a right or indeterminate one) must not increase along the grid, and the chosen rate is
the first whose adjusted mean loss is at most `alpha`. For a new case exchangeable with the
calibration cases, the expected loss is then at most `alpha`. The minute-grid functions of
`iohbounds.ladder` are used directly here because the traces are already minute grids:

```python
>>> from iohbounds import crc_choose, ladder
>>> rng = np.random.default_rng(7)
>>> rates = [0.5, 1, 2, 3, 4, 6, 8, 12, 200]
>>> loss = []
>>> for _ in range(300):
...     x = synth.synthetic_case(rng)                       # full trace (the truth)
...     v = schedules.random_intervals(x, rng)              # what an irregular cuff records
...     truth = 1 if np.sum(x < 65) > 15 else -1            # +1 flagged, -1 not flagged
...     row = []
...     for rate in rates:
...         d = ladder.decide(*ladder.level2_bounds(v, rate)[:2])   # 0 = indeterminate
...         row.append(int(d != 0 and d != truth))
...     loss.append(row)
>>> crc_choose(np.array(loss), np.array(rates), alpha=0.05), crc_choose(np.array(loss), np.array(rates), alpha=0.02)
(0.5, 2.0)

```

The guarantee holds only when calibration and new cases are exchangeable, for example cases
of the same hospital and monitoring practice; it does not require the rate assumption to be
true. `iohbounds.ladder` also has a level 3 (a probability of being flagged under a random-walk
or mean-reverting bridge) and `iohbounds.exact` exact whole-record bounds for any per-minute
indicator, such as time outside a target range; see the [API reference](api.md).
