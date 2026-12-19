# Validation against the reference implementation

The computation rules in `iohbounds.coverage` and `iohbounds.exposure` were first implemented in R for the first author's study of computation rules for a 15-minute hypotension indicator (module M in `R/U28_lib_m.R` of https://github.com/DocDu-1101/ioh-indicator-computation, archived at https://doi.org/10.5281/zenodo.25007104).

`crosscheck_r.py` makes random synthetic cases (arterial and cuff readings at random times, with artifacts, duplicate time stamps, direct and derived MAP values, gaps, and windows that do not start on a whole minute), runs both implementations under 21 rule configurations and compares six measures per case: minutes below 65 mmHg, uncovered minutes, minutes below 55 mmHg, number of episodes, longest episode and lowest MAP.

```bash
git clone https://github.com/DocDu-1101/ioh-indicator-computation /tmp/ref
python validation/crosscheck_r.py /tmp/ref 600 20261214
```

Needs R (4.x) with `data.table` on the PATH. The script exits with status 1 if any value differs.

| Run | Cases | Configurations | Values compared | Differences |
|---|---|---|---|---|
| 2026-12-14, seed 20261214, R 4.3.3, data.table 1.14.10, reference commit 019c9c4 | 600 | 21 | 75,600 | 0 |

The configurations are: one source per case with 5- or 15-minute carry-forward; higher of two sources with 5- or 15-minute carry-forward; the same with minute flooring; with each source carried forward separately; and five-minute arterial medians at each of the five window phases, for one source per case and for the higher of two sources, with and without minute flooring.

No patient data are used.

## Cross-check against the companion study's code

The assumption ladder (`ladder`), the exact bounds (`exact`), conformal risk control (`calibrate`) and the margin schedule (`schedules.margin_schedule`) were first written for the companion study of what intermittent records can decide (its code, version p2-release-r1, archived at https://doi.org/10.5281/zenodo.25218256).

`crosscheck_paper2.py` makes random synthetic records (complete minute traces with dips, turned into gappy records by fixed, random and irregular reading patterns, long holes, trailing gaps and some half-mmHg readings), gives each pair of functions the same input and compares the results exactly: level-1 bounds (carry-forward 0 to 10 minutes), level-2 bounds over a grid of rates (including gaps that need a faster rate), level 2 with a reading tolerance, the two-pass and hybrid bounds, dynamic-programming and interval bounds for a one-sided and a two-sided indicator, level-3 probabilities (random-walk and mean-reverting bridges, same random seed), the AR(1) fit, the three-way decisions, conformal risk control on random monotone loss matrices, and the margin schedule with and without noise, reading tolerance and the slack rule. It also compares `grid.minute_grid` with the companion study's minute reference.

```bash
# download and unpack paper2_code_p2-release-r1.zip from the archive above, then
python validation/crosscheck_paper2.py /path/to/paper2_code 3000 20261217
```

Needs NumPy and SciPy (the companion code uses SciPy). The script exits with status 1 if any result differs.

| Run | Records | Comparisons | Differences |
|---|---|---|---|
| 2026-12-17, seed 20261217, NumPy 2.5.5, SciPy 1.18.1, companion code p2-release-r1 (zip MD5 d272c344553c98822a86700bd4101348) | 3,000 | 156,349 | 0 |

Minute grids built only from valid readings were identical (300 of 300). Where out-of-range values were added, the grids differed only in minutes in which fewer than half of the rows were valid: the companion study leaves such a minute empty, `minute_grid` uses the median of its valid readings. The companion study's pulse-pressure check (systolic minus diastolic at least 5 mmHg) needs systolic and diastolic values, which `Readings` does not hold.

No patient data are used.
