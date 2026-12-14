"""Properties that must hold for every case, checked on random synthetic records (no patient data).

* the covered and uncovered minutes add up to the window, and H55 <= H <= covered;
* the result does not depend on the order of the input readings;
* shifting every time (readings and window) by whole hours changes nothing;
* a longer carry-forward never adds uncovered time and never raises H + U, so a case that
  is not flagged stays not flagged; when the sources are merged before the carry-forward it
  also never lowers H, so a flagged case stays flagged (only indeterminate cases can change).
"""
from dataclasses import replace

import numpy as np
import pytest

from iohbounds import RESEARCH_15, SPEC_5, Rule, exposure, make_readings, schedules, synth

RULES = [
    RESEARCH_15,
    SPEC_5,
    Rule(source="time", carry_min=10),
    Rule(source="max", order="separate", carry_min=5),
    Rule(source="max", carry_min=5, floor_minute=True),
    Rule(source="max", carry_min=5, median_min=5),
    Rule(source="case", carry_min=15, median_min=5, median_phase_min=2),
    Rule(source="case", carry_min=15, spike_mmhg=30, running_median_n=5),
]


def random_cases(n, seed):
    """Records with an arterial line for part of the case, cuff readings at irregular times,
    some readings at the same second, some derived MAP values and some artifacts."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        x = synth.synthetic_case(rng, T=int(rng.integers(40, 121)))
        m = np.arange(x.size)
        t, v, s = [], [], []
        if rng.random() < 0.6:                                   # arterial line from a random minute
            a0 = int(rng.integers(0, x.size // 2))
            keep = m[a0:][rng.random(x.size - a0) < 0.8]
            t += list(60.0 * keep + rng.uniform(0, 59, keep.size))
            v += list(x[keep] + rng.normal(0, 2, keep.size))
            s += ["art"] * keep.size
        cuff = schedules.random_intervals(x, rng)
        cm = np.flatnonzero(~np.isnan(cuff))
        t += list(60.0 * cm)
        v += list(cuff[cm] + rng.normal(0, 4, cm.size))
        s += ["cuff"] * cm.size
        t, v = np.round(np.asarray(t), 1), np.round(np.asarray(v), 0)
        if t.size > 3:                                           # a duplicate time and two artifacts
            t[1] = t[0]
            v[rng.integers(0, v.size, 2)] = [0.0, 250.0]
        direct = rng.random(t.size) < 0.9
        out.append((make_readings(t, v, source=np.array(s, dtype=object), direct=direct),
                    0.0, 60.0 * x.size))
    return out


CASES = random_cases(150, 11)


@pytest.mark.parametrize("rule", RULES, ids=lambda r: r.name or repr(r)[5:60])
def test_minutes_add_up(rule):
    for r, ws, we in CASES:
        e = exposure(r, ws, we, rule)
        assert e.covered + e.uncovered == pytest.approx(e.duration, abs=1e-9)
        assert 0 <= e.minutes_below2 <= e.minutes_below <= e.covered + 1e-9
        assert e.longest_episode <= e.minutes_below + 1e-9


@pytest.mark.parametrize("rule", RULES, ids=lambda r: r.name or repr(r)[5:60])
def test_order_of_readings_does_not_matter(rule):
    rng = np.random.default_rng(3)
    for r, ws, we in CASES:
        p = rng.permutation(len(r))
        shuffled = make_readings(r.t[p], r.value[p], r.source[p], r.direct[p])
        a, b = exposure(r, ws, we, rule), exposure(shuffled, ws, we, rule)
        assert a.__dict__ == pytest.approx(b.__dict__, nan_ok=True)


@pytest.mark.parametrize("rule", RULES, ids=lambda r: r.name or repr(r)[5:60])
def test_shifting_the_time_origin_changes_nothing(rule):
    for k, (r, ws, we) in enumerate(CASES):
        d = 3600.0 * (k % 5 + 1)
        moved = make_readings(r.t + d, r.value, r.source, r.direct)
        a, b = exposure(r, ws, we, rule), exposure(moved, ws + d, we + d, rule)
        assert a.__dict__ == pytest.approx(b.__dict__, nan_ok=True)


@pytest.mark.parametrize("rule", [r for r in RULES if r.median_min is None], ids=lambda r: r.name or repr(r)[5:60])
def test_longer_carry_forward(rule):
    merged = rule.order == "combine"
    for r, ws, we in CASES:
        prev = None
        for c in (1, 2, 5, 10, 15, 30):
            e = exposure(r, ws, we, replace(rule, carry_min=float(c)))
            if prev is not None:
                assert e.uncovered <= prev.uncovered + 1e-9
                assert e.H + e.U <= prev.H + prev.U + 1e-9
                if prev.classify() == "not flagged":
                    assert e.classify() == "not flagged"
                if merged:
                    assert e.H >= prev.H - 1e-9
                    if prev.classify() == "flagged":
                        assert e.classify() == "flagged"
            prev = e


def test_separate_carry_can_lower_h():
    """With order='separate' a longer arterial carry can cover a low cuff minute with a higher
    value, so H is not monotone there (hand-worked: art 80 at 0; cuff 60 at 3 and 70 at 4 min)."""
    r = make_readings([0, 180, 240], [80, 60, 70], source=["art", "cuff", "cuff"])
    short = Rule(source="max", order="separate", carry_min=2)
    long_ = Rule(source="max", order="separate", carry_min=5)
    assert exposure(r, 0, 600, short).H == 1.0       # cuff 60 covers minute 3 to 4
    assert exposure(r, 0, 600, long_).H == 0.0       # arterial 80 now reaches minute 5
