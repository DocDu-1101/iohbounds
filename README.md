# iohbounds

[![PyPI](https://img.shields.io/pypi/v/iohbounds)](https://pypi.org/project/iohbounds/) [![tests](https://github.com/DocDu-1101/iohbounds/actions/workflows/tests.yml/badge.svg)](https://github.com/DocDu-1101/iohbounds/actions/workflows/tests.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25194832.svg)](https://doi.org/10.5281/zenodo.25194832)

Intraoperative hypotension indicators from intermittent blood-pressure records: computation rules and determinability.

> Status: version 0.3.0, an early release. The interface may still change before 1.0.

## Why

Quality indicators and studies of intraoperative hypotension often use a duration threshold, for example "more than 15 cumulative minutes with mean arterial pressure (MAP) below 65 mmHg". Computed from real anaesthesia records, the answer depends on choices that are rarely reported: which source is used when a case has both arterial and cuff readings, how long a reading counts before the next one, whether sources are merged before or after that carry-forward. Cuff records also leave gaps, and in a gap the indicator may simply be undecidable.

`iohbounds` makes these choices explicit and testable:

- **Computation rules** (`Rule`): source selection, carry-forward limit, order of merging, minute flooring and optional window medians for the arterial series; with ready-made rules for a research-style computation (`RESEARCH_15`) and an approximation of a published specification (`SPEC_5`).
- **Artifact handling** as part of the rule: a plausible range (20 to 200 mmHg by default) and, optionally, removal of isolated spikes and a running median over a chosen number of readings.
- **Exposure measures** (`exposure`): minutes below the threshold, uncovered minutes, minutes below a second threshold, area below the threshold, time-weighted average, episodes, lowest value.
- **Three-way classification** (`classify`): flagged, not flagged, or indeterminate, without any assumption about the uncovered time.
- **Bounds under stated assumptions** (`Assumption`, `compare_assumptions`, `iohbounds bounds`): the exact range of minutes below the threshold when the pressure in unrecorded minutes changes by at most a stated rate (level 2), optionally with a tolerance on each reading; level 3 (a probability under a random-walk or mean-reverting bridge) and exact whole-record bounds for any per-minute indicator are in `iohbounds.ladder` and `iohbounds.exact`.
- **Calibration** (`crc_choose`): a rate, or another parameter, chosen by conformal risk control on cases whose full trace is known, so that the expected error on new, exchangeable cases is at most a chosen level.
- **Rule comparison** (`compare_rules`): several rules on the same cases, with the share flagged, not flagged and indeterminate under each rule, cross-tabulations and Cohen's kappa between rules, and a per-case table (`rows`, `to_csv`) for further analysis.
- **Your own data without code** (`iohbounds run`, `read_cases_csv`): a table with one row per reading (CSV; numeric times or ISO date-times; MAP, or systolic and diastolic pressure; any source labels) goes through every rule at once, with a summary, an agreement table and one output row per case and rule.
- **Methods text** (`Rule.describe`, `iohbounds describe`): a paragraph that states every choice of a rule, written from the same object that does the computation; rules can be saved and reloaded as JSON (`Rule.to_dict`, `Rule.from_dict`).
- **Simulation tools** (`iohbounds.schedules`, `iohbounds.synth`): synthetic MAP traces and recording schedules (fixed or random intervals, donor patterns, margin-based adaptive cuff schedules) for studying computation rules where the full trace is known.

The package contains no patient data. All examples and tests use synthetic readings.

## Install

```bash
pip install iohbounds
pip install -e ".[test]"         # from a clone, with the test dependencies
```

## Example

```python
from iohbounds import make_readings, exposure, RESEARCH_15, SPEC_5

# cuff readings (seconds, mmHg) in a 40-minute window
r = make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80], source="cuff")

e15 = exposure(r, 0, 2400, RESEARCH_15)   # 15-minute carry-forward
e5 = exposure(r, 0, 2400, SPEC_5)         # 5-minute carry-forward
print(e15.H, e15.U, e15.classify())       # 21.0 9.0 flagged
print(e5.H, e5.U, e5.classify())          # 11.0 19.0 indeterminate
```

The same record is flagged under one rule and undecidable under the other.

The [tutorial](docs/tutorial.md) goes through every function with small made-up records; its examples are run by the test suite. A complete synthetic walk-through (traces, a cuff schedule, two rules compared with each other and with the truth) is in `examples/quickstart.py`, and `examples/plot_coverage.py` draws a record with its covered and uncovered time under two rules (it needs matplotlib; the package itself needs only NumPy). Every public function is listed in the [API reference](docs/api.md).

## Comparing rules

```python
from iohbounds import compare_rules

# cases: {case_id: (readings, window start, window end)}, times in seconds
res = compare_rules(cases, {"research": RESEARCH_15, "spec": SPEC_5})
print(res.format_summary())                              # shares flagged / not flagged / indeterminate
res.crosstab("research", "spec")                         # 3 x 3 table of classes
res.agreement("research", "spec", "not_flagged")         # agreement and kappa, indeterminate counted as not flagged
res.to_csv("exposure_by_case_and_rule.csv")              # one row per case and rule
```

## Your own data: the command line

```console
$ iohbounds run readings.csv --windows windows.csv --rule RESEARCH_15 --rule SPEC_5 --rule "SPEC_5:carry_min=10" --out results.csv
$ iohbounds describe --rule SPEC_5          # methods text of the rule and of the indicator
$ iohbounds rules                           # predefined rules and every field of a rule
```

`readings.csv` has one row per reading (`case`, `time`, `source`, `map`; optional `sbp`, `dbp`, `direct`), `windows.csv` one row per case (`case`, `start`, `end`). The guide [docs/command_line.md](docs/command_line.md) explains the columns and options and runs the synthetic example files in `examples/data/`.

## Speed

`benchmarks/benchmark.py` times the computation on synthetic cases of 90 to 360 minutes. In one Python process on a 2.3 GHz Intel Xeon cloud processor (Python 3.13, NumPy 2.5), a case with an arterial line (a reading per minute plus a cuff reading every 5 minutes, 266 readings on average) took about 2 to 4.5 ms per rule over three runs (the upper end with five-minute medians) and a cuff-only case 0.6 to 1.7 ms, so 50,000 cases take a few minutes per rule. Reading a synthetic CSV file of 2.2 million readings (8,000 cases) took about 4 seconds and about 230 MB of memory.

## Testing and validation

```bash
pytest
```

The tests include hand-worked cases with their arithmetic written next to the expected values, property checks on random synthetic records (results do not depend on the order of the readings or on the time origin; a longer carry-forward never adds uncovered time), tests of the table reader and the command line, and the examples in the docstrings and in `docs/`. They run on Linux with Python 3.10 to 3.13, and on Windows with Python 3.12, at every change.

`validation/crosscheck_r.py` compares the computation rules with the R implementation used in the author's earlier study on random synthetic cases (21 rule configurations; needs R with `data.table`). See `validation/README.md`.

`validation/crosscheck_paper2.py` compares the assumption ladder, exact bounds, calibration and margin schedule with the published code of the companion study (https://doi.org/10.5281/zenodo.25218256) on random synthetic records (needs SciPy). See `validation/README.md`.

## Citation and related work

To cite the software, use the Zenodo archive: https://doi.org/10.5281/zenodo.25194832 (GitHub's "Cite this repository" button reads `CITATION.cff`).

The computation rules follow the author's earlier study of how computation rules and record coverage change a 15-minute hypotension indicator (Du H, Sun C, medRxiv 2026, https://doi.org/10.64898/2026.12.11.26370210; preprint). The analysis code of that study is archived at https://doi.org/10.5281/zenodo.25007104.

The assumption levels, exact bounds, calibration by conformal risk control and margin-based schedules implement the methods of the author's study of what intermittent records can decide (Du H, Sun C, medRxiv 2026, https://doi.org/10.64898/2026.12.17.26370726; preprint). The analysis code of that study is archived at https://doi.org/10.5281/zenodo.25218256; `validation/crosscheck_paper2.py` compares it with this package.

## License

MIT (see `LICENSE.txt`).
