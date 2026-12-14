"""Hand-worked checks of rule comparison (compare_rules, kappa) and of the optional artifact handling."""
import csv

import numpy as np
import pytest

from iohbounds import (RESEARCH_15, SPEC_5, Rule, cohen_kappa, compare_rules, drop_spikes, exposure,
                       make_readings, running_median, synth)

M = 60.0


def cuff(tmin, mmhg):
    return make_readings([x * M for x in tmin], mmhg, source="cuff")


# Three cases with known classes (times in minutes; window 0-40):
#   a: 60 at 0, 3, 6; 80 at 30, 35 -> 15-min carry: H 21, U 9, flagged; 5-min carry: H 11, U 19, indeterminate
#   b: 80 every 10 minutes        -> 15-min carry: H 0, U 0, not flagged; 5-min carry: H 0, U 20, indeterminate
#   c: 60 every 3 minutes         -> flagged under both (H 40 and 40)
CASES = {
    "a": (cuff([0, 3, 6, 30, 35], [60, 60, 60, 80, 80]), 0, 40 * M),
    "b": (cuff([0, 10, 20, 30], [80] * 4), 0, 40 * M),
    "c": (cuff(range(0, 40, 3), [60] * 14), 0, 40 * M),
}
RULES = {"research": RESEARCH_15, "spec": SPEC_5}


def test_summary_counts_and_shares():
    res = compare_rules(CASES, RULES)
    s = {r["rule"]: r for r in res.summary()}
    assert (s["research"]["flagged"], s["research"]["not_flagged"], s["research"]["indeterminate"]) == (2, 1, 0)
    assert (s["spec"]["flagged"], s["spec"]["not_flagged"], s["spec"]["indeterminate"]) == (1, 0, 2)
    assert s["spec"]["indeterminate_share"] == pytest.approx(2 / 3)


def test_crosstab_rows_are_the_first_rule():
    res = compare_rules(CASES, RULES)
    # rows: research (flagged, not flagged, indeterminate); columns: spec
    assert res.crosstab("research", "spec").tolist() == [[1, 0, 1], [0, 0, 1], [0, 0, 0]]
    assert res.crosstab("spec", "research").tolist() == [[1, 0, 0], [0, 0, 0], [1, 1, 0]]


def test_agreement_modes():
    res = compare_rules(CASES, RULES)
    # three classes: agree on c only; po = 1/3; row margins (2, 1, 0), column margins (1, 0, 2):
    # pe = (2*1 + 1*0 + 0*2) / 9 = 2/9; kappa = (1/3 - 2/9) / (7/9) = 1/7
    a3 = res.agreement("research", "spec", "separate")
    assert a3["n"] == 3 and a3["agreement"] == pytest.approx(1 / 3) and a3["kappa"] == pytest.approx(1 / 7)
    # indeterminate counted as not flagged: research (F, N, F), spec (N, N, F): agree on b and c
    # table [[1, 1], [0, 1]]; po = 2/3; pe = (2*1 + 1*2) / 9 = 4/9; kappa = (2/3 - 4/9) / (5/9) = 0.4
    a2 = res.agreement("research", "spec", "not_flagged")
    assert a2["n"] == 3 and a2["agreement"] == pytest.approx(2 / 3) and a2["kappa"] == pytest.approx(0.4)
    # only cases both rules decide: c (flagged, flagged); kappa undefined (chance agreement 1)
    a1 = res.agreement("research", "spec", "exclude")
    assert a1["n"] == 1 and a1["agreement"] == 1.0 and np.isnan(a1["kappa"])
    with pytest.raises(ValueError):
        res.agreement("research", "spec", "drop")


def test_cohen_kappa_known_values():
    assert cohen_kappa([[10, 0], [0, 10]]) == 1.0
    assert cohen_kappa([[5, 5], [5, 5]]) == 0.0
    assert np.isnan(cohen_kappa([[0, 0], [0, 0]]))
    with pytest.raises(ValueError):
        cohen_kappa([[1, 2, 3]])


def test_rules_as_a_list_and_cases_as_tuples(tmp_path):
    res = compare_rules([(k, *v) for k, v in CASES.items()], [RESEARCH_15, SPEC_5])
    assert res.rule_names == (RESEARCH_15.name, SPEC_5.name)
    rows = res.rows()
    assert len(rows) == 6 and rows[0]["case"] == "a" and rows[0]["class"] == "flagged"
    assert rows[0]["minutes_below"] == 21 and rows[0]["uncovered"] == 9
    path = tmp_path / "out.csv"
    res.to_csv(path)
    with open(path, newline="", encoding="utf-8") as fh:
        back = list(csv.DictReader(fh))
    assert len(back) == 6 and back[3]["class"] == "indeterminate" and float(back[3]["uncovered"]) == 19
    assert "flagged" in res.format_summary()


def test_compare_rules_matches_exposure_on_synthetic_cases():
    rng = np.random.default_rng(7)
    cases = {}
    for i in range(30):
        x = synth.synthetic_case(rng, T=120)
        cases[i] = (synth.minutes_to_readings(x[::4]), 0.0, 120 * M)
    res = compare_rules(cases, RULES, limit=10, strict=False)
    for j, rule in enumerate((RESEARCH_15, SPEC_5)):
        for i, (r, ws, we) in cases.items():
            e = exposure(r, ws, we, rule)
            assert res.exposures[j][i] == e
            assert res.classes[j, i] == e.classify(10, strict=False)


def test_bad_inputs():
    with pytest.raises(ValueError):
        compare_rules(CASES, {})
    with pytest.raises(ValueError):
        compare_rules(CASES, [RESEARCH_15, RESEARCH_15])
    with pytest.raises(TypeError):
        compare_rules(CASES, ["not a rule"])
    with pytest.raises(ValueError):
        compare_rules([("a", *CASES["a"]), ("a", *CASES["b"])], RULES)
    with pytest.raises(KeyError):
        compare_rules(CASES, RULES).crosstab("research", "nope")


# ---- artifact handling -------------------------------------------------------------------

def art(values, step_min=1.0):
    return make_readings([i * step_min * M for i in range(len(values))], values, source="art")


def test_spikes_up_and_down_are_dropped():
    r = drop_spikes(art([80, 80, 140, 80, 80, 30, 80]), 40)
    assert r.value.tolist() == [80, 80, 80, 80, 80]


def test_step_changes_and_small_jumps_are_kept():
    assert drop_spikes(art([80, 80, 50, 50, 50]), 20).value.tolist() == [80, 80, 50, 50, 50]
    assert drop_spikes(art([80, 80, 110, 80]), 40).value.tolist() == [80, 80, 110, 80]  # 30 < 40


def test_spike_needs_close_neighbours():
    r = make_readings([0, 10 * M, 11 * M], [80, 140, 80], source="art")
    assert len(drop_spikes(r, 40, max_gap_s=2 * M)) == 3     # previous reading 10 minutes before
    assert len(drop_spikes(r, 40, max_gap_s=10 * M)) == 2


def test_sources_are_filtered_separately():
    # art 80 at 0 and 2, cuff 140 at 1: no source has three readings, so nothing is a spike
    r = make_readings([0, M, 2 * M], [80, 140, 80], source=["art", "cuff", "art"])
    assert len(drop_spikes(r, 40)) == 3


def test_running_median_by_hand():
    r = running_median(art([80, 50, 80, 80, 50, 50, 80]), 3)
    # windows: [80] | 80 50 80 | 50 80 80 | 80 80 50 | 80 50 50 | 50 50 80 | [80]
    assert r.value.tolist() == [80, 80, 80, 80, 50, 50, 80]
    r5 = running_median(art([80, 50, 80, 80, 50, 50, 80]), 5)
    # windows: [80] | 80 50 80 | 80 50 80 80 50 | 50 80 80 50 50 | 80 80 50 50 80 | 50 50 80 | [80]
    assert r5.value.tolist() == [80, 80, 80, 50, 80, 50, 80]
    with pytest.raises(ValueError):
        running_median(r, 4)


def test_rule_fields_change_the_exposure():
    r = art([75] * 10 + [55] + [75] * 10)         # one reading of 55 at minute 10
    plain = exposure(r, 0, 21 * M, RESEARCH_15)
    assert (plain.H, plain.U) == (1, 0)
    despiked = exposure(r, 0, 21 * M, Rule(spike_mmhg=15))
    assert (despiked.H, despiked.U) == (0, 0)     # 75 at minute 9 now covers minutes 9-11
    smoothed = exposure(r, 0, 21 * M, Rule(running_median_n=3))
    assert (smoothed.H, smoothed.U, smoothed.min_value) == (0, 0, 75)


def test_spike_removal_counts_toward_the_arterial_minimum():
    # ten arterial readings, one of them a spike: after removal nine remain, so the case rule uses the cuff
    r = make_readings([i * M for i in range(10)] + [0.0], [80] * 4 + [150] + [80] * 5 + [60],
                      source=["art"] * 10 + ["cuff"])
    assert exposure(r, 0, 10 * M, RESEARCH_15).H == 0             # arterial source
    assert exposure(r, 0, 10 * M, Rule(spike_mmhg=40)).H == 10    # cuff 60 covers the window


@pytest.mark.parametrize("kw", [{"spike_mmhg": 0}, {"spike_gap_min": 0}, {"running_median_n": 4},
                                {"running_median_n": 1}, {"running_median_n": True}])
def test_rule_validation(kw):
    with pytest.raises(ValueError):
        Rule(**kw)


def test_defaults_leave_results_unchanged():
    rng = np.random.default_rng(11)
    for _ in range(20):
        x = synth.synthetic_case(rng, T=90)
        r = synth.minutes_to_readings(x[::3], source="art")
        base = exposure(r, 0, 90 * M, Rule())
        same = exposure(r, 0, 90 * M, Rule(spike_mmhg=None, running_median_n=None, spike_gap_min=5))
        assert base == same


def _running_median_loop(values, n):
    """Plain loop with the documented window rule, for checking running_median."""
    h, m = n // 2, len(values)
    out = []
    for k in range(m):
        w = min(h, k, m - 1 - k)
        out.append(float(np.median(values[k - w:k + w + 1])))
    return out


def test_running_median_matches_plain_loop():
    rng = np.random.default_rng(7)
    for m_art, m_cuff in [(0, 1), (2, 3), (5, 6), (7, 8), (40, 13), (301, 50)]:
        for n in (3, 5, 7, 9):
            t = np.concatenate([np.sort(rng.uniform(0, 3600, m_art)), np.sort(rng.uniform(0, 3600, m_cuff))])
            v = np.round(rng.normal(75, 15, m_art + m_cuff), 1)
            src = ["art"] * m_art + ["cuff"] * m_cuff
            o = rng.permutation(m_art + m_cuff)
            r = make_readings(t[o], v[o], source=np.array(src, dtype=object)[o])
            got = running_median(r, n)
            for s in ("art", "cuff"):
                sel = np.flatnonzero(r.source == s)
                order = sel[np.argsort(r.t[sel], kind="stable")]
                assert got.value[order].tolist() == _running_median_loop(r.value[order], n)
            assert got.t.tolist() == r.t.tolist()


def test_running_median_rejects_bad_n():
    r = make_readings([0, 60, 120], [80, 80, 80], source="art")
    for bad in (1, 2, 4, 5.5, True, "5"):
        with pytest.raises(ValueError):
            running_median(r, bad)
    assert running_median(r, 3.0).value.tolist() == [80.0, 80.0, 80.0]


def test_comparison_accepts_numpy_index():
    cases = {"a": (make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80]), 0, 2400)}
    res = compare_rules(cases, [RESEARCH_15, SPEC_5])
    assert res.crosstab(np.int64(0), np.int64(1)).tolist() == res.crosstab(0, 1).tolist()
