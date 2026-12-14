"""Cross-check iohbounds against the R reference implementation on random synthetic cases.

The reference is module M of the first author's study (R/U28_lib_m.R in
https://github.com/DocDu-1101/ioh-indicator-computation; Zenodo 10.5281/zenodo.25007104).
Every case is made up by this script: arterial and cuff readings at random times (with
artifacts, duplicate time stamps, direct and derived MAP values and gaps), in windows that do
not start on a whole minute. Both implementations compute H, U, H55, the number of episodes,
the longest episode and the lowest MAP under 21 rule configurations; the script reports every
difference.

Usage:  python validation/crosscheck_r.py <reference repo root> [n_cases] [seed]
Needs R with data.table on the PATH (Rscript).
"""
import csv
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

from iohbounds import Rule, exposure, make_readings

HERE = os.path.dirname(os.path.abspath(__file__))
RULES = {
    "eng15": Rule(source="case", carry_min=15),
    "spec5": Rule(source="max", carry_min=5),
    "spec5_floor": Rule(source="max", carry_min=5, floor_minute=True),
    "spec5_sep": Rule(source="max", carry_min=5, order="separate"),
    "spec15": Rule(source="max", carry_min=15),
    "eng5": Rule(source="case", carry_min=5),
}
for ph in range(5):
    RULES[f"spec5_d3_{ph}"] = Rule(source="max", carry_min=5, median_min=5, median_phase_min=ph)
    RULES[f"eng15_d3_{ph}"] = Rule(source="case", carry_min=15, median_min=5, median_phase_min=ph)
    RULES[f"spec5_d3_floor_{ph}"] = Rule(source="max", carry_min=5, median_min=5, median_phase_min=ph,
                                         floor_minute=True)


def make_case(rng):
    """One synthetic case: list of (t, map, is_map, src) and the window (ws, we) in seconds."""
    ws = float(rng.integers(0, 3600)) + (0.0 if rng.random() < 0.3 else float(rng.integers(1, 60)))
    dur = float(rng.integers(20, 90)) * 60 + float(rng.integers(0, 60))
    we = ws + dur
    level = rng.uniform(55, 85)
    rows = []

    def val(t):
        return round(level + 8 * math.sin(t / 400.0) + rng.normal(0, 4))

    if rng.random() < 0.6:  # arterial readings
        step = float(rng.choice([15, 30, 60, 60, 60]))
        t = ws - float(rng.integers(0, 120))
        while t <= we + 120:
            if rng.random() < 0.03:
                t += float(rng.integers(120, 900))  # gap
                continue
            v = val(t)
            if rng.random() < 0.02:
                v = 250 if rng.random() < 0.5 else 10  # artifact
            rows.append((t, v, True, "art"))
            if rng.random() < 0.05:
                rows.append((t, v + int(rng.integers(-5, 6)), bool(rng.random() < 0.5), "art"))
            t += step + (float(rng.integers(0, 10)) if rng.random() < 0.3 else 0.0)
        if rng.random() < 0.3:  # keep only a few arterial readings (near the 10-reading rule)
            keep = int(rng.integers(5, 14))
            art = [r for r in rows if r[3] == "art"]
            idx = set(rng.choice(len(art), size=min(keep, len(art)), replace=False).tolist()) if art else set()
            rows = [r for i, r in enumerate(art) if i in idx]
    if rng.random() < 0.8:  # cuff readings
        t = ws - float(rng.integers(0, 300)) + float(rng.integers(0, 60))
        while t <= we + 300:
            v = val(t) - 3
            direct = bool(rng.random() < 0.8)
            rows.append((t, v, direct, "cuff"))
            if not direct:
                rows.append((t, v + int(rng.integers(-3, 4)), True, "cuff"))
            t += float(rng.choice([60, 120, 180, 300, 300, 600, 900])) + float(rng.integers(0, 30))
    return rows, ws, we


def main():
    ref_root = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261214
    rng = np.random.default_rng(seed)
    cases = {f"C{i:04d}": make_case(rng) for i in range(n)}
    tmp = tempfile.mkdtemp()
    fc, fw, fo = (os.path.join(tmp, x) for x in ("cases.csv", "windows.csv", "ref.csv"))
    with open(fc, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["LOG_ID", "t", "map", "is_map", "src"])
        for cid, (rows, _, _) in cases.items():
            for t, v, d, s in rows:
                if 20 <= v <= 200:  # step 1 of the reference (artifact rule) is done before module M
                    w.writerow([cid, repr(t), v, "TRUE" if d else "FALSE", s])
    with open(fw, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["LOG_ID", "ws", "we"])
        for cid, (_, ws, we) in cases.items():
            w.writerow([cid, repr(ws), repr(we)])
    env = dict(os.environ, LC_ALL="C.UTF-8", LANG="C.UTF-8")
    subprocess.run(["Rscript", os.path.join(HERE, "run_reference.R"), ref_root, fc, fw, fo], check=True, env=env)
    ref = {}
    with open(fo) as f:
        for r in csv.DictReader(f):
            ref[(r["cfg"], r["LOG_ID"])] = r
    fields = [("H", "minutes_below"), ("U", "uncovered"), ("H55", "minutes_below2"),
              ("n_ep", "n_episodes"), ("longest", "longest_episode"), ("min_map", "min_value")]
    n_cmp = n_diff = 0
    for cfg, rule in RULES.items():
        for cid, (rows, ws, we) in cases.items():
            rd = make_readings([r[0] for r in rows], [r[1] for r in rows], source=[r[3] for r in rows],
                               direct=[r[2] for r in rows]) if rows else make_readings([], [])
            e = exposure(rd, ws, we, rule)
            rr = ref.get((cfg, cid))
            if rr is None:
                n_diff += 1
                print("missing in reference:", cfg, cid)
                continue
            for rf, pf in fields:
                a = float(rr[rf]) if rr[rf] not in ("", "NA") else float("nan")
                b = float(getattr(e, pf))
                same = (math.isnan(a) and math.isnan(b)) or abs(a - b) < 1e-6
                n_cmp += 1
                if not same:
                    n_diff += 1
                    if n_diff <= 20:
                        print(f"DIFF {cfg} {cid} {rf}: reference {a}, iohbounds {b}")
    print(f"cases {n}, configurations {len(RULES)}, values compared {n_cmp}, differences {n_diff}")
    sys.exit(1 if n_diff else 0)


if __name__ == "__main__":
    main()
