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
