"""Running time of iohbounds on synthetic cases (no patient data).

Each case is a synthetic MAP trace of 90 to 360 minutes (iohbounds.synth). Two kinds of
record are timed:

* arterial line: one arterial reading per minute plus a cuff reading every 5 minutes;
* cuff only: cuff readings at intervals drawn from schedules.EXAMPLE_INTERVALS.

For each rule the script reports the time per case for `exposure` (computation of the
coverage, the exposure measures and the class).

Usage:  python benchmarks/benchmark.py [n_cases] [seed]
"""
import platform
import sys
import time

import numpy as np

import iohbounds
from iohbounds import RESEARCH_15, SPEC_5, Rule, exposure, make_readings, schedules, synth

RULES = {
    "RESEARCH_15": RESEARCH_15,
    "SPEC_5": SPEC_5,
    "SPEC_5 with 5-min arterial medians": Rule(source="max", carry_min=5, median_min=5),
    "RESEARCH_15 with spike removal and running median": Rule(spike_mmhg=40, running_median_n=5),
}


def make_cases(n, rng):
    art_cases, cuff_cases = [], []
    for _ in range(n):
        x = synth.synthetic_case(rng)
        m = np.arange(x.size)
        cuff = schedules.fixed_interval(x, 5)
        k = ~np.isnan(cuff)
        r = make_readings(np.r_[60.0 * m, 60.0 * m[k]], np.r_[x, cuff[k]],
                          source=["art"] * x.size + ["cuff"] * int(k.sum()))
        art_cases.append((r, 0.0, 60.0 * x.size))
        rec = schedules.random_intervals(x, rng)
        cuff_cases.append((synth.minutes_to_readings(rec), 0.0, 60.0 * x.size))
    return art_cases, cuff_cases


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 2026
    rng = np.random.default_rng(seed)
    art_cases, cuff_cases = make_cases(n, rng)
    print(f"iohbounds {iohbounds.__version__}, NumPy {np.__version__}, Python {platform.python_version()}, "
          f"{platform.machine()} {platform.processor() or ''}".rstrip())
    print(f"{n} cases of each kind; mean readings per case: arterial-line records "
          f"{np.mean([len(c[0]) for c in art_cases]):.0f}, cuff-only records {np.mean([len(c[0]) for c in cuff_cases]):.0f}")
    for kind, cases in (("arterial line", art_cases), ("cuff only", cuff_cases)):
        for name, rule in RULES.items():
            t0 = time.perf_counter()
            for r, ws, we in cases:
                exposure(r, ws, we, rule)
            dt = time.perf_counter() - t0
            print(f"{kind:14s} {name:52s} {1000 * dt / n:7.2f} ms per case")


if __name__ == "__main__":
    main()
