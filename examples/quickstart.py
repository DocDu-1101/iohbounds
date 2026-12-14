"""A complete synthetic walk-through of iohbounds (no patient data; every value is generated here).

1. Generate synthetic minute-by-minute MAP traces: the "truth".
2. Record them as a cuff would (intervals of 2 to 15 minutes, drawn from an invented mixture).
3. Compute the indicator "more than 15 minutes with MAP < 65 mmHg" from the records under two
   computation rules and compare with the truth.

Run:  python examples/quickstart.py
"""
import numpy as np

from iohbounds import RESEARCH_15, SPEC_5, exposure, schedules, synth

rng = np.random.default_rng(2026)
N = 1000
traces = [synth.synthetic_case(rng) for _ in range(N)]
truth = np.array([np.sum(x < 65) > 15 for x in traces])
print(f"synthetic cases: {N}; truly flagged (> 15 min below 65): {truth.mean():.1%}")

# cuff record: intervals drawn from schedules.EXAMPLE_INTERVALS (invented, not from patient data)
records = [schedules.random_intervals(x, rng) for x in traces]
print(f"cuff readings per hour: {np.mean([schedules.readings_per_hour(v) for v in records]):.1f}")

for name, rule in [("research rule (15-min carry)", RESEARCH_15), ("specification (5-min carry)", SPEC_5)]:
    cls = []
    for v in records:
        r = synth.minutes_to_readings(v)  # readings at the start of each recorded minute
        cls.append(exposure(r, 0.0, 60.0 * v.size, rule).classify())
    cls = np.array(cls)
    flagged, indet = cls == "flagged", cls == "indeterminate"
    decided = ~indet
    wrong = np.mean(decided & (flagged != truth))
    print(f"{name:30s} flagged {flagged.mean():5.1%}  indeterminate {indet.mean():5.1%}  "
          f"decided but wrong {wrong:5.1%}")
