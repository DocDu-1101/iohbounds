"""Hand-worked cases for the computation rules.

The six synthetic cases and their expected values come from the worked example of the first
author's study (examples/synthetic_bp in https://doi.org/10.5281/zenodo.25007104), where the
same values were checked against the R implementation used in that study. Times are in
minutes; H = minutes below 65 mmHg, U = uncovered minutes.
"""
import pytest

from iohbounds import RESEARCH_15, SPEC_5, Rule, classify, exposure, make_readings

M = 60.0
SPEC_SEP = Rule(source="max", carry_min=5, order="separate")
SPEC_15 = Rule(source="max", carry_min=15)
SPEC_D3 = Rule(source="max", carry_min=5, median_min=5)


def case(tmin, mmhg, src):
    return make_readings([x * M for x in tmin], mmhg, source=src)


CASES = {
    "short_episode": (case(range(30), [75] * 11 + [55, 55] + [75] * 17, "art"), 0, 30),
    "source_order": (make_readings([0, 2 * M], [80, 60], source=["art", "cuff"]), 0, 10),
    "flagged": (case(range(0, 58, 3), [60] * 7 + [80] * 13, "cuff"), 0, 60),
    "indeterminate": (case([0, 3, 6, 30, 35], [60, 60, 60, 80, 80], "cuff"), 0, 40),
    "not_flagged": (case([0, 3, 20, 25, 30, 35], [60, 80, 80, 80, 80, 80], "cuff"), 0, 40),
    "carry_limit": (case([0, 10, 20], [60, 60, 60], "cuff"), 0, 30),
}

# (case, rule, H, U, why)
EXPECTED = [
    ("short_episode", RESEARCH_15, 2, 0, "two 1-minute readings of 55"),
    ("short_episode", SPEC_5, 2, 0, "same readings, 1 minute each"),
    ("short_episode", SPEC_D3, 0, 0, "median of 75, 55, 55, 75, 75 is 75"),
    ("source_order", SPEC_5, 5, 3, "combined first: 80 covers 0-2, then 60 covers 2-7"),
    ("source_order", SPEC_SEP, 2, 3, "80 carried to 5 outranks 60, which is left with 5-7"),
    ("flagged", RESEARCH_15, 21, 0, "seven readings of 60, 3 minutes each"),
    ("flagged", SPEC_5, 21, 0, "as above"),
    ("indeterminate", RESEARCH_15, 21, 9, "60 at minute 6 is carried 15 minutes to minute 21; 21-30 uncovered"),
    ("indeterminate", SPEC_5, 11, 19, "60 at 0, 3, 6 covers 0-11; 11-30 uncovered"),
    ("not_flagged", SPEC_5, 3, 12, "60 covers 0-3; 80 covers 3-8; 8-20 uncovered"),
    ("carry_limit", SPEC_5, 15, 15, "each reading covers 5 of its 10 minutes"),
    ("carry_limit", SPEC_15, 30, 0, "each reading covers its 10 minutes"),
]


@pytest.mark.parametrize("name,rule,H,U,why", EXPECTED, ids=[f"{c}-{r.carry_min:g}-{r.source}-{r.order}-{r.median_min}" for c, r, *_ in EXPECTED])
def test_hand_case(name, rule, H, U, why):
    r, a, b = CASES[name]
    e = exposure(r, a * M, b * M, rule)
    assert e.H == pytest.approx(H), why
    assert e.U == pytest.approx(U), why


def test_classes_of_the_three_class_cases():
    got = {n: exposure(CASES[n][0], CASES[n][1] * M, CASES[n][2] * M, SPEC_5).classify() for n in ("flagged", "indeterminate", "not_flagged")}
    assert got == {"flagged": "flagged", "indeterminate": "indeterminate", "not_flagged": "not flagged"}


def test_carry_limit_changes_the_class():
    r, a, b = CASES["carry_limit"]
    assert exposure(r, a * M, b * M, SPEC_5).classify() == "indeterminate"
    assert exposure(r, a * M, b * M, SPEC_15).classify() == "flagged"


@pytest.mark.parametrize("H,U,strict,want", [
    (16, 0, True, "flagged"), (15, 0, True, "not flagged"), (15, 0, False, "flagged"),
    (10, 5, True, "not flagged"), (10, 5, False, "indeterminate"), (10, 6, True, "indeterminate"),
    (10, 4, False, "not flagged"),
])
def test_classify_limits(H, U, strict, want):
    assert classify(H, U, 15, strict) == want
