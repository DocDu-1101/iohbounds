# Changelog

All notable changes are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses [semantic versioning](https://semver.org/).

## [Unreleased]

## [0.3.0] - 2026-12-19

Results under the existing rules do not change.

### Added
- Bounds under stated assumptions about the unrecorded minutes: `Assumption` (level 1: no assumption, optionally after a carry-forward; level 2: at most `r` mmHg per minute, optionally with a tolerance `delta` on each reading), `bounds`, `Bounds` and `compare_assumptions`, which returns the same kind of comparison as `compare_rules`; `Assumption.describe` writes the methods paragraph.
- Command `iohbounds bounds` (`--carry`, `--rate`, `--delta`, `--use art|cuff`): shares, agreement and one row per case and assumption.
- `iohbounds.ladder`: level 1 to 3 bounds and decisions on a minute grid (exact level-2 bounds with per-gap rate relaxation; level 3 as a probability under a random-walk or mean-reverting bridge).
- `iohbounds.exact`: exact whole-record bounds for any per-minute indicator by dynamic programming, interval propagation, and two-pass envelopes with a reading tolerance.
- `crc_choose`: parameter choice by conformal risk control.
- `schedules.margin_schedule`: margin-based adaptive cuff schedule.
- Tutorial section 8 (bounds and calibration).
- `validation/crosscheck_paper2.py`: compares these modules with the published code of the companion study on synthetic records (3,000 records, 156,349 comparisons, no difference).

### Changed
- `Comparison.format_summary` takes the name of its first column; `Comparison.rows` and `to_csv` use the fields of whatever the comparison holds (exposures or bounds).

## [0.2.0] - 2026-12-15

Results under the existing rules do not change: the new options are off by default, and the cross-check against the R implementation (600 synthetic cases, 21 rule configurations, 75,600 values) shows no difference.

### Added
- `compare_rules`: run several rules on the same cases; per-rule shares of flagged, not flagged and indeterminate cases; 3 x 3 cross-tabulations and agreement with Cohen's kappa between two rules (indeterminate cases as a third class, counted as not flagged, or excluded); one row per case and rule (`rows`, `to_csv`).
- Optional artifact handling as fields of `Rule`: removal of isolated spikes (`spike_mmhg`, `spike_gap_min`) and a running median over a number of readings (`running_median_n`); also available as the functions `drop_spikes`, `running_median` and `filter_artifacts`.
- Command line `iohbounds` (`run`, `describe`, `rules`) and the table reader behind it (`read_cases_csv`, `cases_from_columns`, `parse_times`): one row per reading in a CSV file (numeric times or ISO 8601 date-times; MAP, or systolic and diastolic pressure for a derived MAP; source labels translated with a map), time windows from a second file or the span of the readings; a summary, pairwise agreement and one output row per case and rule. The reader works row by row and keeps the readings in compact arrays (roughly 100 bytes per reading). Synthetic example files in `examples/data/` and the guide `docs/command_line.md`.
- Methods text written from a rule: `Rule.describe`, `describe_rule`, `describe_indicator`; rules saved and loaded as JSON with `Rule.to_dict` and `Rule.from_dict`.
- `docs/tutorial.md`, with examples run by the test suite, and `docs/api.md`, generated from the docstrings (a test keeps it current).
- Property tests on random synthetic records: results do not depend on the order of the input readings or on the time origin; covered and uncovered minutes add up to the window; a longer carry-forward never adds uncovered time or raises H + U, and never lowers H when sources are merged before the carry-forward.
- `benchmarks/benchmark.py`: running time on synthetic cases.
- `examples/plot_coverage.py`: a figure of one record under two rules (readings, covered and uncovered time), computed by the package; needs matplotlib.
- The tests also run on Windows.

### Changed
- `examples/quickstart.py` uses `compare_rules` and also reports the agreement of the two rules.
- README and `CITATION.cff` give the Zenodo DOI (10.5281/zenodo.25194832).
- The licence file is now `LICENSE.txt` (same MIT text), as SoftwareX asks for README.md and LICENSE.txt in the repository.

## [0.1.1] - 2026-12-14

No code changes. Released again so that the Zenodo GitHub integration archives the package and assigns a DOI (the integration was switched on after 0.1.0 was published).

## [0.1.0] - 2026-12-14

First release.

### Added
- Readings, cleaning (20-200 mmHg) and one value per time point (direct MAP preferred, then median).
- Computation rules: source (`case`, `time`, `max`), carry-forward limit, merging order, minute flooring, five-minute (or other) arterial window medians with phase.
- Exposure measures and three-way classification (flagged / not flagged / indeterminate).
- Minute grid.
- Simulation tools: synthetic MAP traces, fixed and random recording intervals, donor patterns.
- Tests on synthetic data only (hand-worked cases); validation script against the R reference implementation.
