"""Bounds under stated assumptions, for many cases at once (synthetic records only)."""
import csv
import io

import numpy as np
import pytest

from iohbounds import ladder, make_readings, schedules, synth
from iohbounds.assumptions import Assumption, Bounds, bounds, compare_assumptions
from iohbounds.cli import main
from iohbounds.grid import minute_grid
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "data"


def hb(b):
    return (b.H_min, b.H_max)


def test_assumption_checks_its_fields():
    for kwargs in [dict(level=3), dict(level=1, r=2), dict(level=1, delta=1), dict(level=1, carry=-1),
                   dict(level=1, carry=2.5), dict(level=2), dict(level=2, r=0), dict(level=2, r=2, carry=5),
                   dict(level=2, r=2, delta=-1), dict(level=1, source="both")]:
        with pytest.raises(ValueError):
            Assumption(**kwargs)
    assert Assumption(level=1, carry=5, source="cuff").label == "level 1, carry 5 min, cuff only"
    assert Assumption(level=2, r=2.5, delta=3).label == "level 2, r = 2.5, delta = 3"
    assert Assumption(level=2, r=2, name="mine").label == "mine"


def test_bounds_match_the_ladder_on_the_minute_grid():
    rng = np.random.default_rng(3)
    for _ in range(40):
        x = synth.synthetic_case(rng)
        v = schedules.random_intervals(x, rng)
        r = synth.minutes_to_readings(v, offset=7.0)
        ws, we = 0.0, 60.0 * x.size
        g = minute_grid(r, ws, we)
        assert np.array_equal(np.isnan(g), np.isnan(v)) and np.allclose(g[~np.isnan(g)], v[~np.isnan(v)])
        assert hb(bounds(r, ws, we, Assumption(level=1))) == ladder.level1_bounds(v)[:2]
        assert hb(bounds(r, ws, we, Assumption(level=1, carry=5))) == ladder.level1_bounds(v, carry=5)[:2]
        b = bounds(r, ws, we, Assumption(level=2, r=3))
        assert (b.H_min, b.H_max, b.relaxed) == ladder.level2_bounds(v, 3)
        assert hb(bounds(r, ws, we, Assumption(level=2, r=3, delta=2))) == ladder.level2_bounds_delta(v, 3, 2)
        assert b.minutes == x.size and b.recorded == int(np.sum(~np.isnan(v)))


def test_bounds_contain_the_truth_and_widen_with_the_rate():
    rng = np.random.default_rng(5)
    for _ in range(60):
        x = synth.synthetic_case(rng)
        v = schedules.random_intervals(x, rng)
        r = synth.minutes_to_readings(v)
        ws, we = 0.0, 60.0 * x.size
        true_low = int(np.sum(x < 65))
        b1 = bounds(r, ws, we, Assumption(level=1))
        assert b1.H_min <= true_low <= b1.H_max
        r_true = float(np.max(np.abs(np.diff(x))))          # the trace obeys its own largest step
        b = bounds(r, ws, we, Assumption(level=2, r=r_true))
        assert b.H_min <= true_low <= b.H_max
        prev = None
        for rate in (0.5, 1, 2, 4, 8, 16, 200):
            b = bounds(r, ws, we, Assumption(level=2, r=rate))
            if prev is not None:
                assert b.H_min <= prev.H_min and b.H_max >= prev.H_max
            prev = b
        assert hb(prev) == hb(b1)                                 # a very large rate assumes nothing


def test_classify_and_compare_assumptions():
    assert Bounds(16, 16, 30, 30).classify() == "flagged"
    assert Bounds(15, 15, 30, 30).classify() == "not flagged"
    assert Bounds(15, 15, 30, 30).classify(strict=False) == "flagged"
    assert Bounds(10, 15, 30, 20).classify(strict=False) == "indeterminate"
    assert Bounds(10, 14, 30, 20).classify(strict=False) == "not flagged"
    cases = {"a": (make_readings([0, 600, 1200], [60, 60, 60], source="cuff"), 0, 1260),
             "b": (make_readings([0, 600, 1200], [90, 90, 90], source="cuff"), 0, 1260)}
    res = compare_assumptions(cases, {"none": Assumption(level=1), "slow": Assumption(level=2, r=1)})
    assert res.crosstab("none", "slow").tolist() == [[0, 0, 0], [0, 0, 0], [1, 1, 0]]
    rows = res.rows()
    assert list(rows[0]) == ["case", "rule", "H_min", "H_max", "minutes", "recorded", "relaxed", "class"]
    with pytest.raises(ValueError):
        compare_assumptions(cases, [Assumption(level=1), Assumption(level=1)])
    with pytest.raises(ValueError):
        compare_assumptions(cases, [])
    with pytest.raises(TypeError):
        compare_assumptions(cases, ["level 1"])


def test_describe_states_every_choice():
    text = Assumption(level=2, r=2.5, delta=4, source="cuff").describe(limit=10, theta=60, strict=False)
    for part in ["cuff readings only", "at most 2.5 mmHg per minute", "within 4 mmHg",
                 "at least 10 minutes with MAP below 60 mmHg"]:
        assert part in text
    assert "carried forward" in Assumption(level=1, carry=5).describe()
    assert "both arterial and cuff" in Assumption(level=1).describe()


def test_cli_bounds(tmp_path):
    out_csv = tmp_path / "b.csv"
    buf = io.StringIO()
    code = main(["bounds", str(EXAMPLES / "synthetic_readings.csv"), "--windows",
                 str(EXAMPLES / "synthetic_windows.csv"), "--use", "cuff", "--carry", "5", "--rate", "2",
                 "--out", str(out_csv), "--methods"], out=buf)
    text = buf.getvalue()
    assert code == 0 and "cuff readings only" in text and "level 2, r = 2" in text
    assert "Unrecorded minutes were bounded" in text
    with open(out_csv, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 12 * 3 and {r["rule"] for r in rows} == {"level 1", "level 1, carry 5 min", "level 2, r = 2"}
    code = main(["bounds", str(EXAMPLES / "synthetic_readings.csv"), "--windows",
                 str(EXAMPLES / "synthetic_windows.csv"), "--rate", "2", "--rate", "2"], out=io.StringIO())
    assert code == 1


def test_command_line_guide_matches_a_real_run():
    """The bounds example in docs/command_line.md is the output of a real run."""
    doc = (Path(__file__).resolve().parents[1] / "docs" / "command_line.md").read_text(encoding="utf-8")
    block = doc.split("$ iohbounds bounds", 1)[1].split("```", 1)[0].splitlines()[2:]
    buf = io.StringIO()
    main(["bounds", str(EXAMPLES / "synthetic_readings.csv"), "--windows", str(EXAMPLES / "synthetic_windows.csv"),
          "--use", "cuff", "--carry", "5", "--rate", "2", "--rate", "4"], out=buf)
    real = buf.getvalue().splitlines()
    for line in block:
        if line.strip() and not line.startswith("wrote"):
            assert line in real, line
