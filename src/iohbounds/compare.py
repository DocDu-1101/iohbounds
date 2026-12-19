"""Run several computation rules on the same cases and compare the results.

A sensitivity analysis of a duration-threshold indicator asks how the answer moves when the
computation rule changes. :func:`compare_rules` computes the exposure of every case under
every rule; the returned :class:`Comparison` gives, per rule, the number and share of cases
flagged, not flagged and indeterminate, and, for any two rules, the cross-tabulation of
their classes and Cohen's kappa.

Agreement can be measured in three ways (``indeterminate=``):

* ``"separate"``: three classes, flagged / not flagged / indeterminate;
* ``"not_flagged"``: two classes, with indeterminate cases counted as not flagged, as a
  report of the flagged share alone would count them;
* ``"exclude"``: two classes, on the cases that both rules decide.

The package has no table library as a dependency: :meth:`Comparison.rows` returns one
dictionary per case and rule (ready for ``pandas.DataFrame``), and :meth:`Comparison.to_csv`
writes them to a file.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, fields

import numpy as np

from .coverage import Rule
from .exposure import FLAG, INDET, LIMIT, NOFLAG, THETA, THETA2, Exposure, exposure

#: Class labels in the order used by :meth:`Comparison.crosstab`.
CLASSES = (FLAG, NOFLAG, INDET)
MODES = ("separate", "not_flagged", "exclude")


def cohen_kappa(table) -> float:
    """Cohen's kappa of a square agreement table (rows: one rater, columns: the other).

    Returns ``nan`` when the table is empty or chance agreement is 1.

    >>> cohen_kappa([[20, 5], [10, 15]])
    0.4
    """
    t = np.asarray(table, dtype=float)
    if t.ndim != 2 or t.shape[0] != t.shape[1]:
        raise ValueError("table must be square")
    n = t.sum()
    if n == 0:
        return float("nan")
    po = np.trace(t) / n
    pe = float(np.sum(t.sum(axis=1) * t.sum(axis=0))) / n ** 2
    if pe >= 1.0:
        return float("nan")
    return float(round((po - pe) / (1.0 - pe), 12))


def _as_cases(cases):
    items = cases.items() if isinstance(cases, dict) else ((c[0], c[1:]) for c in cases)
    ids, data = [], []
    for cid, rest in items:
        if len(rest) != 3:
            raise ValueError("each case must be (readings, ws, we)")
        ids.append(cid)
        data.append(tuple(rest))
    if len(set(ids)) != len(ids):
        raise ValueError("case ids must be unique")
    return ids, data


def _as_rules(rules):
    if isinstance(rules, Rule):
        rules = [rules]
    if isinstance(rules, dict):
        names, rl = list(rules.keys()), list(rules.values())
    else:
        rl = list(rules)
        names = None
    if not rl:
        raise ValueError("give at least one rule")
    if not all(isinstance(r, Rule) for r in rl):
        raise TypeError("rules must be Rule objects")
    if names is None:
        names = [r.name or f"rule {j + 1}" for j, r in enumerate(rl)]
    if len(set(names)) != len(names):
        raise ValueError("rule names must be unique")
    return [str(n) for n in names], rl


@dataclass(frozen=True)
class Comparison:
    """Exposures and classes of the same cases under several rules (see :func:`compare_rules`)."""

    case_ids: tuple
    rule_names: tuple
    rules: tuple
    exposures: tuple
    classes: np.ndarray
    limit: float
    strict: bool

    def _index(self, rule) -> int:
        if isinstance(rule, (int, np.integer)):
            return int(rule)
        try:
            return self.rule_names.index(rule)
        except ValueError:
            raise KeyError(f"no rule named {rule!r}") from None

    def summary(self) -> list:
        """Per rule: the number of cases and the number and share flagged, not flagged and indeterminate."""
        out = []
        n = len(self.case_ids)
        for j, name in enumerate(self.rule_names):
            c = self.classes[j]
            k = {lab: int(np.sum(c == lab)) for lab in CLASSES}
            out.append({"rule": name, "n": n,
                        "flagged": k[FLAG], "not_flagged": k[NOFLAG], "indeterminate": k[INDET],
                        "flagged_share": k[FLAG] / n if n else float("nan"),
                        "not_flagged_share": k[NOFLAG] / n if n else float("nan"),
                        "indeterminate_share": k[INDET] / n if n else float("nan")})
        return out

    def crosstab(self, a, b) -> np.ndarray:
        """3 x 3 table of case counts: rows are the classes under rule ``a``, columns under rule ``b``,
        both in the order of :data:`CLASSES` (flagged, not flagged, indeterminate)."""
        ca, cb = self.classes[self._index(a)], self.classes[self._index(b)]
        t = np.zeros((3, 3), dtype=int)
        for i, x in enumerate(CLASSES):
            for j, y in enumerate(CLASSES):
                t[i, j] = int(np.sum((ca == x) & (cb == y)))
        return t

    def agreement(self, a, b, indeterminate: str = "separate") -> dict:
        """Share of cases with the same class under rules ``a`` and ``b``, and Cohen's kappa.

        ``indeterminate`` is ``"separate"``, ``"not_flagged"`` or ``"exclude"`` (see the module
        documentation). Returns a dictionary with ``n`` (cases compared), ``agreement`` and ``kappa``.
        """
        if indeterminate not in MODES:
            raise ValueError(f"indeterminate must be one of {MODES}")
        t = self.crosstab(a, b)
        if indeterminate == "not_flagged":
            t = np.array([[t[0, 0], t[0, 1] + t[0, 2]],
                          [t[1, 0] + t[2, 0], t[1:, 1:].sum()]])
        elif indeterminate == "exclude":
            t = t[:2, :2]
        n = int(t.sum())
        return {"n": n, "agreement": float(np.trace(t) / n) if n else float("nan"),
                "kappa": cohen_kappa(t), "indeterminate": indeterminate}

    def _fields(self) -> list:
        first = next((e for row in self.exposures for e in row), None)
        return [f.name for f in fields(first if first is not None else Exposure)]

    def rows(self) -> list:
        """One dictionary per case and rule: case id, rule name, every exposure field and the class.

        For a comparison of assumptions (:func:`~iohbounds.assumptions.compare_assumptions`)
        the fields are those of :class:`~iohbounds.assumptions.Bounds`.
        """
        names = self._fields()
        out = []
        for j, rname in enumerate(self.rule_names):
            for i, cid in enumerate(self.case_ids):
                e = self.exposures[j][i]
                row = {"case": cid, "rule": rname}
                row.update({k: getattr(e, k) for k in names})
                row["class"] = str(self.classes[j, i])
                out.append(row)
        return out

    def to_csv(self, path) -> None:
        """Write :meth:`rows` to a CSV file."""
        rows = self.rows()
        cols = ["case", "rule"] + self._fields() + ["class"]
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)

    def format_summary(self, header: str = "rule") -> str:
        """The summary as a plain-text table (percentages of all cases); ``header`` names the first column."""
        s = self.summary()
        width = max([len(header)] + [len(r["rule"]) for r in s])
        lines = [f"{header:<{width}}  {'n':>6}  {'flagged':>8}  {'not flagged':>11}  {'indeterminate':>13}"]
        for r in s:
            lines.append(f"{r['rule']:<{width}}  {r['n']:>6}  {r['flagged_share']:>8.1%}  "
                         f"{r['not_flagged_share']:>11.1%}  {r['indeterminate_share']:>13.1%}")
        return "\n".join(lines)


def compare_rules(cases, rules, limit: float = LIMIT, strict: bool = True,
                  theta: float = THETA, theta2: float = THETA2) -> Comparison:
    """Exposure and three-way class of every case under every rule.

    ``cases`` is a dictionary ``{case_id: (readings, ws, we)}`` or a sequence of
    ``(case_id, readings, ws, we)`` tuples (window ends in seconds). ``rules`` is a dictionary
    ``{name: Rule}`` or a sequence of rules (named by ``Rule.name``, else ``"rule 1"``, ...).
    ``limit`` and ``strict`` set the indicator as in :func:`~iohbounds.exposure.classify`.

    >>> from iohbounds import RESEARCH_15, SPEC_5, make_readings
    >>> cases = {"a": (make_readings([0, 180, 360, 1800, 2100], [60, 60, 60, 80, 80]), 0, 2400),
    ...          "b": (make_readings([0, 600, 1200, 1800], [80, 80, 80, 80]), 0, 2400)}
    >>> res = compare_rules(cases, {"research": RESEARCH_15, "spec": SPEC_5})
    >>> [(r["rule"], r["flagged"], r["indeterminate"]) for r in res.summary()]
    [('research', 1, 0), ('spec', 0, 2)]
    >>> res.crosstab("research", "spec").tolist()
    [[0, 0, 1], [0, 0, 1], [0, 0, 0]]
    """
    ids, data = _as_cases(cases)
    names, rl = _as_rules(rules)
    exps, cls = [], np.empty((len(rl), len(ids)), dtype=object)
    for j, rule in enumerate(rl):
        row = []
        for i, (r, ws, we) in enumerate(data):
            e = exposure(r, ws, we, rule, theta, theta2)
            row.append(e)
            cls[j, i] = e.classify(limit, strict)
        exps.append(tuple(row))
    return Comparison(tuple(ids), tuple(names), tuple(rl), tuple(exps), cls, float(limit), bool(strict))


__all__ = ["CLASSES", "Comparison", "cohen_kappa", "compare_rules"]
