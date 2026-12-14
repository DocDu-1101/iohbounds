# iohbounds

[![PyPI](https://img.shields.io/pypi/v/iohbounds)](https://pypi.org/project/iohbounds/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25194832.svg)](https://doi.org/10.5281/zenodo.25194832)

Intraoperative hypotension indicators from intermittent blood-pressure records: computation rules and determinability.

> Status: version 0.1.1, an early release. The interface may still change before 1.0.

## Why

Quality indicators and studies of intraoperative hypotension often use a duration threshold, for example "more than 15 cumulative minutes with mean arterial pressure (MAP) below 65 mmHg". Computed from real anaesthesia records, the answer depends on choices that are rarely reported: which source is used when a case has both arterial and cuff readings, how long a reading counts before the next one, whether sources are merged before or after that carry-forward. Cuff records also leave gaps, and in a gap the indicator may simply be undecidable.

`iohbounds` makes these choices explicit and testable:

- **Computation rules** (`Rule`): source selection, carry-forward limit, order of merging, minute flooring and optional window medians for the arterial series; with ready-made rules for a research-style computation (`RESEARCH_15`) and an approximation of a published specification (`SPEC_5`).
- **Exposure measures** (`exposure`): minutes below the threshold, uncovered minutes, minutes below a second threshold, area below the threshold, time-weighted average, episodes, lowest value.
- **Three-way classification** (`classify`): flagged, not flagged, or indeterminate, without any assumption about the uncovered time.
- **Simulation tools** (`iohbounds.schedules`, `iohbounds.synth`): synthetic MAP traces and recording schedules (fixed or random intervals, donor patterns) for studying computation rules where the full trace is known.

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

A complete synthetic walk-through (traces, a cuff schedule and the rules) is in `examples/quickstart.py`.

## Testing and validation

```bash
pytest
```

The tests include hand-worked cases with their arithmetic written next to the expected values.

`validation/crosscheck_r.py` compares the computation rules with the R implementation used in the first author's study on random synthetic cases (21 rule configurations; needs R with `data.table`). See `validation/README.md`.

## Citation and related work

To cite the software, use the Zenodo archive: https://doi.org/10.5281/zenodo.25194832 (GitHub's "Cite this repository" button reads `CITATION.cff`).

The computation rules follow the first author's study of how computation rules and record coverage change a 15-minute hypotension indicator (Du H, Sun C, medRxiv 2026, https://doi.org/10.64898/2026.12.11.26370210; under journal review). The analysis code of that study is archived at https://doi.org/10.5281/zenodo.25007104.

## License

MIT (see `LICENSE.txt`).
