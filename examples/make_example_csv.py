"""Write the synthetic example files used by docs/command_line.md (no patient data).

examples/data/synthetic_readings.csv  one row per reading: case, time, source, map, sbp, dbp
examples/data/synthetic_windows.csv   one row per case: case, start, end

Twelve made-up cases on a made-up date (2000-01-01): four with an arterial line (one reading
per minute) and a cuff reading every 5 minutes, eight with cuff readings only; cuff values
differ from the underlying pressure by a few mmHg. Times are ISO
8601 date-times. Every tenth cuff reading has systolic and diastolic pressure but no MAP (the
package derives the MAP), and two readings are out-of-range artifacts.

Usage:  python examples/make_example_csv.py
"""
import csv
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from iohbounds import schedules, synth

OUT = Path(__file__).resolve().parent / "data"


def main(seed=2026):
    rng = np.random.default_rng(seed)
    t0 = datetime(2000, 1, 1, 8, 0, 0)
    rows, wins = [], []
    n_cuff = 0
    for k in range(12):
        cid = f"case{k + 1:02d}"
        x = synth.synthetic_case(rng)
        start = t0 + timedelta(minutes=int(rng.integers(0, 120)))
        wins.append((cid, start, start + timedelta(minutes=int(x.size))))
        rec = []
        if k < 4:
            rec += [(m, "art", float(x[m])) for m in range(x.size)]
            cuff = schedules.fixed_interval(x, 5)
        else:
            cuff = schedules.random_intervals(x, rng)
        # cuff readings differ from the arterial pressure by a few mmHg
        rec += [(m, "cuff", float(cuff[m] + rng.normal(0.0, 4.0))) for m in np.flatnonzero(~np.isnan(cuff))]
        rec.sort(key=lambda r: (r[0], r[1]))
        for m, src, v in rec:
            when = (start + timedelta(minutes=int(m))).isoformat(sep=" ")
            if src == "cuff":
                n_cuff += 1
                if n_cuff % 10 == 0:   # SBP and DBP only: MAP = (SBP + 2 DBP) / 3 = v
                    rows.append((cid, when, src, "", f"{v + 20:.0f}", f"{v - 10:.0f}"))
                    continue
            rows.append((cid, when, src, f"{v:.0f}", "", ""))
    # two artifacts: a zero from a flushed line and an impossible cuff value
    rows.insert(25, ("case01", rows[24][1], "art", "0", "", ""))
    rows.insert(len(rows) // 2, (rows[len(rows) // 2][0], rows[len(rows) // 2][1], "cuff", "260", "", ""))
    OUT.mkdir(exist_ok=True)
    with open(OUT / "synthetic_readings.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "time", "source", "map", "sbp", "dbp"])
        w.writerows(rows)
    with open(OUT / "synthetic_windows.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "start", "end"])
        w.writerows((c, a.isoformat(sep=" "), b.isoformat(sep=" ")) for c, a, b in wins)
    print(f"wrote {len(rows)} readings of {len(wins)} cases to {OUT}")


if __name__ == "__main__":
    main()
