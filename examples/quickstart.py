"""A complete synthetic walk-through of iohbounds (no patient data; every value is generated here).

1. Generate synthetic minute-by-minute MAP traces: the "truth".
2. Record them as a cuff would (intervals of 2 to 15 minutes, drawn from an invented mixture).
3. Compute the indicator "more than 15 minutes with MAP < 65 mmHg" from the records under two
   computation rules, compare the rules with each other and with the truth.

Run:  python examples/quickstart.py
"""
import numpy as np

from iohbounds import RESEARCH_15, SPEC_5, compare_rules, schedules, synth

rng = np.random.default_rng(2026)
N = 1000
traces = [synth.synthetic_case(rng) for _ in range(N)]
truth = np.array([np.sum(x < 65) > 15 for x in traces])
print(f"synthetic cases: {N}; truly flagged (> 15 min below 65): {truth.mean():.1%}")

# cuff record: intervals drawn from schedules.EXAMPLE_INTERVALS (invented, not from patient data)
records = [schedules.random_intervals(x, rng) for x in traces]
print(f"cuff readings per hour: {np.mean([schedules.readings_per_hour(v) for v in records]):.1f}")

# readings at the start of each recorded minute; window = the whole trace
cases = {i: (synth.minutes_to_readings(v), 0.0, 60.0 * v.size) for i, v in enumerate(records)}
rules = {"research rule (15-min carry)": RESEARCH_15, "specification (5-min carry)": SPEC_5}
res = compare_rules(cases, rules)
print(res.format_summary())

for j, name in enumerate(res.rule_names):
    cls = res.classes[j]
    decided = cls != "indeterminate"
    wrong = np.mean(decided & ((cls == "flagged") != truth))
    print(f"{name:30s} decided but wrong {wrong:5.1%}")

a, b = res.rule_names
for mode in ("not_flagged", "separate"):
    ag = res.agreement(a, b, mode)
    print(f"agreement of the two rules (indeterminate: {mode}): {ag['agreement']:.1%}, kappa {ag['kappa']:.3f}")
