# Your own data: tables and the command line

Blood-pressure readings exported from an anaesthesia record are commonly a table with one
row per reading. iohbounds reads such a table directly, from Python or from the command
line, with no table library needed. The example files in `examples/data/` are synthetic
(made-up cases on a made-up date, written by `examples/make_example_csv.py`); never put patient
data into an issue or a pull request.

## The two files

**Readings**, one row per reading:

| column   | content                                                                                   |
|----------|-------------------------------------------------------------------------------------------|
| `case`   | case identifier (text)                                                                    |
| `time`   | time of the reading: a number (seconds; see `--time-unit`) or an ISO 8601 date-time such as `2000-01-01 08:15:00` |
| `source` | `art` (arterial line) or `cuff`; other labels can be translated with `--source-map ABP=art,NIBP=cuff`; without this column use `--source cuff` |
| `map`    | mean arterial pressure in mmHg; empty, `NA`, `NaN` and the like count as missing          |
| `sbp`, `dbp` | optional: where `map` is missing, the MAP is derived as (SBP + 2 DBP) / 3 and counted as derived |
| `direct` | optional: whether the MAP was recorded directly (`1/0`, `true/false`, `yes/no`); without it a recorded MAP counts as direct |

**Windows**, one row per case: `case`, `start`, `end`, in the same kind of time as the
readings (numbers with numbers, date-times with date-times). A case in the windows file
with no reading is kept: its whole window is uncovered. Readings of a case that is not in the
windows file are an error unless `--ignore-extra` is given. Without a windows file, `--span`
uses each case's first to last reading as its window.

Date-times without a time zone are taken as they are written (08:15 is 15 minutes after
08:00). If a record crosses a change of clock (daylight saving time), write the date-times
with an offset, such as `2000-03-26T01:55:00+01:00`, or use numeric times. The file is read
row by row and kept in compact arrays (roughly 100 bytes per reading), so files with millions
of readings do not need special handling.

Other column names can be given with `--case-col`, `--time-col`, `--map-col` and so on, and
another delimiter with `--delimiter ";"`.

## Running the rules

```console
$ iohbounds run examples/data/synthetic_readings.csv --windows examples/data/synthetic_windows.csv \
    --rule RESEARCH_15 --rule SPEC_5 --rule "SPEC_5:carry_min=10" --out results.csv
iohbounds 0.3.0: 12 cases, 3 rule(s); indicator: more than 15 minutes below 65 mmHg

rule                      n   flagged  not flagged  indeterminate
RESEARCH_15              12     41.7%        58.3%           0.0%
SPEC_5                   12     41.7%         8.3%          50.0%
SPEC_5:carry_min=10      12     41.7%        41.7%          16.7%

agreement                                n    same   kappa   same*  kappa*
RESEARCH_15 vs SPEC_5                   12   50.0%   0.357  100.0%   1.000
RESEARCH_15 vs SPEC_5:carry_min=10      12   83.3%   0.714  100.0%   1.000
SPEC_5 vs SPEC_5:carry_min=10           12   66.7%   0.529  100.0%   1.000
same: cases in the same class; kappa: Cohen's kappa;
indeterminate as a class of its own, or (*) counted as not flagged

wrote results.csv (one row per case and rule)
```

`results.csv` has one row per case and rule with every exposure measure (duration, covered and
uncovered minutes, minutes below 65 and 55 mmHg, area below 65 mmHg, time-weighted average,
episodes, longest episode, lowest value) and the class. The agreement table gives, for each
pair of rules, the share of cases in the same class and Cohen's kappa, first with
indeterminate as a class of its own and then (*) with indeterminate counted as not flagged
(as a report of the flagged share alone would count it). The example shows why both matter: the two
predefined rules flag the same five cases, so a report of flagged shares sees no difference,
but six of the seven cases that the research rule calls not flagged cannot be decided under
the specification's rule.

The indicator is set with `--limit` (minutes), `--theta` (mmHg) and `--at-least` ("at least"
instead of "more than" the limit).

## Bounds under stated assumptions

`iohbounds bounds` reads the same files and asks a different question: which cases can the
record decide if one states an assumption about the unrecorded minutes? Each case is reduced
to one value per minute; level 1 assumes nothing (with `--carry`, after a carry-forward of at
most that many minutes), and level 2 assumes that the pressure changes by at most `--rate`
mmHg per minute between readings (with `--delta`, each reading is only known to within that
many mmHg). `--use cuff` builds the minute grid from the cuff readings alone, as for a patient
without an arterial line.

```console
$ iohbounds bounds examples/data/synthetic_readings.csv --windows examples/data/synthetic_windows.csv \
    --use cuff --carry 5 --rate 2 --rate 4 --out bounds.csv
iohbounds 0.3.0: 12 cases, 4 assumption(s); indicator: more than 15 minutes below 65 mmHg
minute grid from cuff readings only; r in mmHg per minute

assumption                 n   flagged  not flagged  indeterminate
level 1                   12     25.0%         0.0%          75.0%
level 1, carry 5 min      12     41.7%         8.3%          50.0%
level 2, r = 2            12     33.3%        58.3%           8.3%
level 2, r = 4            12     33.3%        33.3%          33.3%

agreement                                    n    same   kappa   same*  kappa*
level 1 vs level 1, carry 5 min             12   75.0%   0.520   83.3%   0.636
level 1 vs level 2, r = 2                   12   33.3%   0.220   91.7%   0.800
level 1 vs level 2, r = 4                   12   58.3%   0.375   91.7%   0.800
level 1, carry 5 min vs level 2, r = 2      12   33.3%   0.135   91.7%   0.824
level 1, carry 5 min vs level 2, r = 4      12   50.0%   0.250   91.7%   0.824
level 2, r = 2 vs level 2, r = 4            12   75.0%   0.625  100.0%   1.000
same: cases in the same class; kappa: Cohen's kappa;
indeterminate as a class of its own, or (*) counted as not flagged

wrote bounds.csv (one row per case and assumption)
```

`bounds.csv` has one row per case and assumption: the smallest and largest possible minutes
below the threshold (`H_min`, `H_max`), the window length and recorded minutes in whole
minutes, the number of gaps whose readings needed a faster change than the rate (`relaxed`),
and the class. A slower rate is a stronger assumption and decides more cases. The two levels
are not nested: a carry-forward assumes no change for a few minutes, a rate allows some
change in every gap. In this example one case flagged after the 5-minute carry-forward is not
flagged under a rate of 2 mmHg per minute, and one case not flagged after the carry-forward is
undecided under that rate. `--methods` prints the methods paragraph of each
assumption; the tutorial shows how to choose the rate with a guarantee on the error.

## Writing a rule

A rule can be

* a predefined rule: `RESEARCH_15` or `SPEC_5`;
* a predefined rule with changed fields: `SPEC_5:carry_min=10,floor_minute=true`;
* fields alone, changed from the default rule: `source=max,carry_min=10,name=my rule`;
* a JSON file with one object of fields or a list of them (an object may name a predefined
  rule under `"base"`), such as the file that `--rules-json rules.json` writes.

`iohbounds rules` lists the predefined rules and every field.

## Methods text

`iohbounds describe` (or `--methods` with `run`) prints a methods paragraph for each rule,
written from the rule object itself:

```console
$ iohbounds describe --rule SPEC_5
[SPEC_5]
Readings with a missing mean arterial pressure (MAP) or a MAP outside 20 to 200 mmHg were removed as artifacts. Readings were used if their exact time lay within the time window, both ends included. Several readings of one source at the same time point were reduced to one value: the median of the directly recorded MAP values, or of the MAP values derived from systolic and diastolic pressure where none was recorded directly. At each time point, the higher of the arterial and cuff values was used. Each value counted from its time point until the next time point, for at most 5 minutes and never beyond the end of the window. Time covered by no value was counted as uncovered; no value was assumed there.

[indicator]
For each case, the minutes covered by a value below 65 mmHg (H) and the uncovered minutes (U) were counted. A case was classified as flagged if H was more than 15 minutes, as not flagged if H + U was at most 15 minutes, so that the case would not be flagged even if every uncovered minute had been below 65 mmHg, and as indeterminate otherwise.
```

## From Python

The same reader is `iohbounds.read_cases_csv`; columns that are already in memory (lists,
NumPy arrays or the columns of a data frame) go through `iohbounds.cases_from_columns`:

```python
>>> from iohbounds import cases_from_columns, compare_rules, RESEARCH_15, SPEC_5
>>> cases = cases_from_columns(
...     case=["a", "a", "a", "b", "b"],
...     t=[0, 180, 360, 0, 600],                 # seconds
...     value=[60, 60, 60, 80, 80],
...     source="cuff",
...     windows={"a": (0, 2400), "b": (0, 1200)})
>>> res = compare_rules(cases, {"research": RESEARCH_15, "spec": SPEC_5})
>>> [(r["rule"], r["flagged"], r["not_flagged"], r["indeterminate"]) for r in res.summary()]
[('research', 1, 1, 0), ('spec', 0, 1, 1)]

```

With pandas: `cases_from_columns(df["case"], df["seconds"], df["map"], df["source"], windows=...)`.
