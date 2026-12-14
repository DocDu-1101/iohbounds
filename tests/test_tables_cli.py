"""Reading long-format tables, the command line, rule descriptions and rule JSON (made-up data)."""
import csv
import io
import json
from pathlib import Path

import numpy as np
import pytest

from iohbounds import RESEARCH_15, SPEC_5, Rule, compare_rules, exposure, make_readings
from iohbounds.cli import main, parse_rules
from iohbounds.describe import describe_indicator, describe_rule
from iohbounds.tables import cases_from_columns, parse_times, read_cases_csv

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "data"


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    return str(path)


def run_cli(args):
    buf = io.StringIO()
    code = main(args, out=buf)
    return code, buf.getvalue()


# --- times -------------------------------------------------------------------------------

def test_times_numbers_units_and_iso():
    assert parse_times(["0", "90"]).tolist() == [0.0, 90.0]
    assert parse_times(["1", "2.5"], unit="min").tolist() == [60.0, 150.0]
    assert parse_times(["0.5"], unit="h").tolist() == [1800.0]
    t = parse_times(["2000-01-01 08:00:00", "2000-01-01T08:01:30", "2000-01-01 09:00"])
    assert (t - t[0]).tolist() == [0.0, 90.0, 3600.0]
    z = parse_times(["2000-01-01T08:00:00Z", "2000-01-01T16:00:00+08:00"])
    assert z[0] == z[1]


def test_times_errors():
    with pytest.raises(ValueError):
        parse_times(["08:00 tomorrow"])
    with pytest.raises(ValueError):
        parse_times(["2000-01-01 08:00:00", "2000-01-01T08:00:00+08:00"])
    with pytest.raises(ValueError):
        parse_times(["1"], unit="days")


# --- columns -----------------------------------------------------------------------------

def test_cases_from_columns_windows_span_and_empty_cases():
    case = ["a", "a", "a", "b"]
    t = [0, 300, 900, 60]
    v = [70, 60, 80, 90]
    src = ["cuff", "cuff", "art", "cuff"]
    c = cases_from_columns(case, t, v, src, True, windows={"a": (0, 1200), "b": (0, 600), "c": (0, 600)})
    assert list(c) == ["a", "b", "c"]
    assert len(c["a"][0]) == 3 and c["a"][0].source.tolist() == src[:3]
    assert len(c["c"][0]) == 0                       # no reading: the whole window is uncovered
    e = exposure(*c["c"])
    assert (e.covered, e.uncovered) == (0.0, 10.0)
    s = cases_from_columns(case[:3], t[:3], v[:3], src[:3], span=True)
    assert s["a"][1:] == (0.0, 900.0)
    with pytest.raises(ValueError):                  # b has a single reading
        cases_from_columns(["b"], [60], [90], span=True)


def test_cases_from_columns_errors():
    with pytest.raises(ValueError):                  # neither windows nor span
        cases_from_columns(["a"], [0], [70])
    with pytest.raises(ValueError):                  # readings of a case without a window
        cases_from_columns(["a", "b"], [0, 0], [70, 70], windows={"a": (0, 60)})
    c = cases_from_columns(["a", "b"], [0, 0], [70, 70], windows={"a": (0, 60)}, extra="ignore")
    assert list(c) == ["a"]
    with pytest.raises(ValueError):                  # window ends before it starts
        cases_from_columns(["a"], [0], [70], windows={"a": (60, 0)})
    with pytest.raises(ValueError):                  # lengths differ
        cases_from_columns(["a", "a"], [0], [70, 70], windows={"a": (0, 60)})


# --- CSV ---------------------------------------------------------------------------------

def test_read_csv_derived_map_direct_flag_and_source_map(tmp_path):
    rp = write_csv(tmp_path / "r.csv", ["case", "time", "source", "map", "sbp", "dbp", "direct"], [
        ("x", "0", "ABP", "64", "", "", "1"),
        ("x", "60", "NIBP", "", "100", "40", ""),        # derived: (100 + 80) / 3 = 60
        ("x", "120", "NIBP", "NA", "", "", ""),          # missing: dropped later as an artifact
        ("x", "180", "NIBP", "66", "", "", "no"),
    ])
    wp = write_csv(tmp_path / "w.csv", ["case", "start", "end"], [("x", "0", "600")])
    c = read_cases_csv(rp, wp, source_map={"ABP": "art", "NIBP": "cuff"})
    r, ws, we = c["x"]
    assert r.source.tolist() == ["art", "cuff", "cuff", "cuff"]
    assert r.value[0] == 64 and r.value[1] == 60 and np.isnan(r.value[2]) and r.value[3] == 66
    assert r.direct.tolist() == [True, False, True, False]
    assert (ws, we) == (0.0, 600.0)


def test_read_csv_errors(tmp_path):
    wp = write_csv(tmp_path / "w.csv", ["case", "start", "end"], [("x", "0", "600")])
    bad_src = write_csv(tmp_path / "a.csv", ["case", "time", "source", "map"], [("x", "0", "ABP", "70")])
    with pytest.raises(ValueError, match="source_map"):
        read_cases_csv(bad_src, wp)
    no_src = write_csv(tmp_path / "b.csv", ["case", "time", "map"], [("x", "0", "70")])
    with pytest.raises(ValueError, match="default_source"):
        read_cases_csv(no_src, wp)
    assert read_cases_csv(no_src, wp, default_source="cuff")["x"][0].source.tolist() == ["cuff"]
    bad_num = write_csv(tmp_path / "c.csv", ["case", "time", "source", "map"], [("x", "0", "cuff", "7O")])
    with pytest.raises(ValueError, match="line 2"):
        read_cases_csv(bad_num, wp)
    iso_w = write_csv(tmp_path / "iw.csv", ["case", "start", "end"], [("x", "2000-01-01 08:00", "2000-01-01 09:00")])
    num_r = write_csv(tmp_path / "d.csv", ["case", "time", "source", "map"], [("x", "0", "cuff", "70")])
    with pytest.raises(ValueError, match="same kind"):
        read_cases_csv(num_r, iso_w)
    dup_w = write_csv(tmp_path / "dw.csv", ["case", "start", "end"], [("x", "0", "60"), ("x", "0", "90")])
    with pytest.raises(ValueError, match="more than once"):
        read_cases_csv(num_r, dup_w)


def test_example_files_match_the_library():
    """The CSV route gives the same exposures as building the readings by hand."""
    cases = read_cases_csv(EXAMPLES / "synthetic_readings.csv", EXAMPLES / "synthetic_windows.csv")
    assert len(cases) == 12
    with open(EXAMPLES / "synthetic_readings.csv", newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["case"] == "case05"]
    t = parse_times([r["time"] for r in rows])
    v = [float(r["map"]) if r["map"] else (float(r["sbp"]) + 2 * float(r["dbp"])) / 3 for r in rows]
    d = [bool(r["map"]) for r in rows]
    by_hand = make_readings(t, v, source=[r["source"] for r in rows], direct=d)
    r, ws, we = cases["case05"]
    for rule in (RESEARCH_15, SPEC_5):
        assert exposure(r, ws, we, rule) == exposure(by_hand, ws, we, rule)


# --- command line ------------------------------------------------------------------------

def test_cli_run_matches_compare_rules(tmp_path):
    out_csv, rules_json = tmp_path / "res.csv", tmp_path / "rules.json"
    code, text = run_cli(["run", str(EXAMPLES / "synthetic_readings.csv"), "--windows",
                          str(EXAMPLES / "synthetic_windows.csv"), "--rule", "RESEARCH_15", "--rule", "SPEC_5",
                          "--rule", "SPEC_5:carry_min=10", "--out", str(out_csv),
                          "--rules-json", str(rules_json), "--methods"])
    assert code == 0
    cases = read_cases_csv(EXAMPLES / "synthetic_readings.csv", EXAMPLES / "synthetic_windows.csv")
    ten = Rule(source="max", carry_min=10.0, name="SPEC_5:carry_min=10")
    ref = compare_rules(cases, {"RESEARCH_15": RESEARCH_15, "SPEC_5": SPEC_5, "SPEC_5:carry_min=10": ten})
    for line in ref.format_summary().splitlines():
        assert line in text
    with open(out_csv, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 36
    assert [r["class"] for r in rows] == [r["class"] for r in ref.rows()]
    rules = [Rule.from_dict(d) for d in json.loads(rules_json.read_text())]
    assert rules[1] == SPEC_5 and rules[2] == ten
    assert describe_rule(SPEC_5) in text and describe_indicator() in text


def test_cli_rules_from_json_and_span(tmp_path):
    spec = tmp_path / "mine.json"
    spec.write_text(json.dumps([{"base": "SPEC_5"}, {"name": "carry 10", "source": "max", "carry_min": 10}]))
    pairs = parse_rules(str(spec))
    assert [p[0] for p in pairs] == ["SPEC_5", "carry 10"]
    assert pairs[0][1] == SPEC_5 and pairs[1][1].carry_min == 10.0
    code, text = run_cli(["run", str(EXAMPLES / "synthetic_readings.csv"), "--span", "--rule", str(spec)])
    assert code == 0 and "carry 10" in text


def test_cli_errors(tmp_path, capsys):
    code, _ = run_cli(["run", str(EXAMPLES / "synthetic_readings.csv"), "--span", "--rule", "SPEC_5:carry=10"])
    assert code == 1 and "unknown field" in capsys.readouterr().err
    code, _ = run_cli(["describe", "--rule", "NO_SUCH_RULE"])
    assert code == 1
    code, _ = run_cli(["run", str(tmp_path / "missing.csv"), "--span"])
    assert code == 1
    with pytest.raises(SystemExit):                  # --windows or --span is required
        run_cli(["run", str(EXAMPLES / "synthetic_readings.csv")])


def test_cli_describe_and_rules():
    code, text = run_cli(["describe", "--rule", "RESEARCH_15", "--limit", "10", "--at-least"])
    assert code == 0 and "at least 10 minutes" in text and describe_rule(RESEARCH_15) in text
    code, text = run_cli(["describe", "--rule", "source=time,carry_min=3", "--json"])
    d = json.loads(text)[0]
    assert d["source"] == "time" and d["carry_min"] == 3.0 and d["name"] == "source=time,carry_min=3"
    code, text = run_cli(["rules"])
    assert code == 0 and "RESEARCH_15" in text and "running_median_n" in text


# --- descriptions and JSON ---------------------------------------------------------------

def test_every_field_shows_in_the_description():
    base = describe_rule(Rule())
    changed = [Rule(lo=30), Rule(hi=180), Rule(spike_mmhg=40), Rule(spike_mmhg=40, spike_gap_min=3),
               Rule(running_median_n=5), Rule(floor_minute=True), Rule(art_min=5), Rule(carry_min=7),
               Rule(source="time"), Rule(source="max"), Rule(source="max", order="separate"),
               Rule(median_min=5), Rule(median_min=5, median_phase_min=2), Rule(median_min=5, median_obs_min=3),
               Rule(median_min=5, median_carry_min=1)]
    texts = [describe_rule(r) for r in changed]
    assert all(t != base for t in texts)
    assert len(set(texts)) == len(texts)
    assert "within 3 minutes" in texts[3] and "at least 5 arterial readings" in texts[6]


def test_rule_dict_round_trip():
    for r in (RESEARCH_15, SPEC_5, Rule(source="max", order="separate", median_min=None, spike_mmhg=35.0,
                                         running_median_n=7, floor_minute=True)):
        d = json.loads(json.dumps(r.to_dict()))
        assert Rule.from_dict(d) == r
    with pytest.raises(ValueError):
        Rule.from_dict({"carry": 5})


def test_read_csv_formats(tmp_path):
    # semicolons, a byte-order mark, blank lines, short rows, milliseconds, time zones
    p = tmp_path / "r.csv"
    p.write_text("﻿case;time;source;map\nx;0;NIBP;70\n\nx;60000;NIBP\nx;120000;ABP;NA\n", encoding="utf-8")
    c = read_cases_csv(p, span=True, delimiter=";", time_unit="ms", source_map={"NIBP": "cuff", "ABP": "art"})
    r, ws, we = c["x"]
    assert (ws, we) == (0.0, 120.0) and r.t.tolist() == [0.0, 60.0, 120.0]
    assert r.source.tolist() == ["cuff", "cuff", "art"] and np.isnan(r.value[1:]).all()
    rp = write_csv(tmp_path / "z.csv", ["case", "time", "map"],
                   [("x", "2000-01-01T08:00:00Z", "70"), ("x", "2000-01-01T10:05:00+02:00", "60")])
    wp = write_csv(tmp_path / "zw.csv", ["case", "start", "end"], [("x", "2000-01-01T08:00:00+00:00", "2000-01-01T08:10:00Z")])
    r, ws, we = read_cases_csv(rp, wp, default_source="ART")["x"]
    assert (r.t - ws).tolist() == [0.0, 300.0] and we - ws == 600.0 and r.source.tolist() == ["art", "art"]


def test_read_csv_more_errors(tmp_path):
    made = []

    def readings(rows, header=("case", "time", "source", "map")):
        made.append(write_csv(tmp_path / f"r{len(made)}.csv", list(header), rows))
        return made[-1]

    wp = write_csv(tmp_path / "w.csv", ["case", "start", "end"], [("x", "0", "600")])
    empty = tmp_path / "empty.csv"
    empty.write_text("", encoding="utf-8")
    cases = [
        (dict(readings_path=str(empty), span=True), "empty"),
        (dict(readings_path=readings([("x", "0", "cuff", "70")], header=("id", "time", "source", "map")), span=True), "no column 'case'"),
        (dict(readings_path=readings([("x", "0", "cuff")], header=("case", "time", "source")), span=True), "no column 'map'"),
        (dict(readings_path=readings([("x", "0", "70")], header=("case", "time", "map")), span=True, default_source="arm"), "default_source"),
        (dict(readings_path=readings([("", "0", "cuff", "70")]), span=True), "line 2: missing case identifier"),
        (dict(readings_path=readings([("x", "", "cuff", "70")]), span=True), "line 2: missing time"),
        (dict(readings_path=readings([("x", "0", "cuff", "70"), ("x", "soon", "cuff", "70")]), span=True), "line 3: time 'soon' is not a number"),
        (dict(readings_path=readings([("x", "noon", "cuff", "70")]), span=True), "neither a number nor an ISO 8601"),
        (dict(readings_path=readings([("x", "2000-01-01 08:00", "cuff", "70"), ("x", "2000-01-01T08:05Z", "cuff", "70")]), span=True), "with and without a time zone"),
        (dict(readings_path=readings([("x", "0", "cuff", "70", "maybe")], header=("case", "time", "source", "map", "direct")), span=True), "direct must be"),
        (dict(readings_path=readings([("x", "0", "cuff", "70")]), span=True, time_unit="days"), "time unit"),
        (dict(readings_path=readings([("x", "0", "cuff", "70")]), windows_path=wp, span=True), "either"),
        (dict(readings_path=readings([("x", "0", "cuff", "70")]),
              windows_path=write_csv(tmp_path / "w2.csv", ["case", "start", "end"], [("", "0", "600")])), "line 2: missing case identifier"),
        (dict(readings_path=readings([("x", "0", "cuff", "70")]),
              windows_path=write_csv(tmp_path / "w3.csv", ["case", "start", "end"], [("x", "600", "0")])), "must end after it starts"),
    ]
    for kwargs, message in cases:
        with pytest.raises(ValueError, match=message):
            read_cases_csv(**kwargs)
    with pytest.raises(ValueError, match="same length"):
        cases_from_columns(["x"], [0, 1], [70], span=True)
    with pytest.raises(ValueError, match="one entry per reading"):
        cases_from_columns(["x", "x"], [0, 1], [70, 70], source=["cuff"], span=True)
    with pytest.raises(ValueError, match="extra"):
        cases_from_columns(["x"], [0], [70], span=True, extra="keep")


def test_cli_rule_specs_and_module_entry(tmp_path, capsys, monkeypatch):
    import runpy
    import sys

    ((label, rule),) = parse_rules("source=max,carry_min=10,floor_minute=yes,median_min=none,name=mine")
    assert label == "mine" and rule.source == "max" and rule.carry_min == 10
    assert rule.floor_minute is True and rule.median_min is None
    for bad in ["SPEC_9", "SPEC_5:carry_min=ten", "SPEC_5:floor_minute=perhaps", "SPEC_5:carry", "SPEC_5:speed=3"]:
        with pytest.raises(ValueError):
            parse_rules(bad)
    code, text = run_cli(["rules"])
    assert code == 0 and "RESEARCH_15" in text and "fields:" in text
    rp = write_csv(tmp_path / "r.csv", ["case", "time", "source", "map"], [("x", "0", "NIBP", "60"), ("x", "1200", "NIBP", "60")])
    code, _ = run_cli(["run", rp, "--span", "--source-map", "NIBP"])
    assert code == 1 and "LABEL=art" in capsys.readouterr().err
    code, text = run_cli(["run", rp, "--span", "--source-map", "NIBP=cuff", "--rule", "SPEC_5"])
    assert code == 0 and "SPEC_5" in text
    monkeypatch.setattr(sys, "argv", ["iohbounds", "describe", "--rule", "RESEARCH_15"])
    with pytest.raises(SystemExit) as stop:
        runpy.run_module("iohbounds", run_name="__main__")
    assert stop.value.code == 0 and "15 min" in capsys.readouterr().out
