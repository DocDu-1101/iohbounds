"""Command-line interface: ``iohbounds run``, ``bounds``, ``describe`` and ``rules``.

``iohbounds run readings.csv --windows windows.csv`` reads the cases (see
:func:`iohbounds.tables.read_cases_csv`), computes every case under every rule given with
``--rule`` (default: ``RESEARCH_15`` and ``SPEC_5``), prints the share of cases flagged, not
flagged and indeterminate under each rule and the agreement of every pair of rules, and with
``--out`` writes one row per case and rule to a CSV file.

A rule is given as

* a predefined name: ``RESEARCH_15`` or ``SPEC_5``;
* a predefined name with changed fields: ``SPEC_5:carry_min=10,floor_minute=true``;
* fields alone, starting from the default rule: ``source=max,carry_min=10``;
* a JSON file (``rules.json``) with one object of fields or a list of them; an object may
  name a predefined rule under ``"base"``.

``iohbounds bounds readings.csv --windows windows.csv --carry 5 --rate 2`` classifies every
case under stated assumptions about the unrecorded minutes (see :mod:`iohbounds.assumptions`):
level 1 without carry-forward, level 1 with each ``--carry`` limit, and level 2 with each
``--rate``.

``iohbounds describe`` prints the methods text of the rules and of the indicator;
``iohbounds rules`` lists the predefined rules and the fields a rule has.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import fields, replace
from pathlib import Path

from . import __version__
from .assumptions import Assumption, compare_assumptions
from .compare import compare_rules
from .coverage import RESEARCH_15, SPEC_5, Rule
from .describe import describe_indicator, describe_rule
from .tables import TIME_UNITS, read_cases_csv

PREDEFINED = {"RESEARCH_15": RESEARCH_15, "SPEC_5": SPEC_5}
_INT = {"art_min"}
_OPT_INT = {"running_median_n"}
_OPT_FLOAT = {"median_min", "spike_mmhg"}
_BOOL = {"floor_minute"}
_STR = {"source", "order", "name"}


def _value(field: str, text: str):
    t = text.strip()
    if field in _STR:
        return t
    if field in _BOOL:
        if t.lower() in ("1", "true", "yes"):
            return True
        if t.lower() in ("0", "false", "no"):
            return False
        raise ValueError(f"{field} must be true or false")
    if (field in _OPT_INT or field in _OPT_FLOAT) and t.lower() == "none":
        return None
    try:
        return int(t) if field in _INT | _OPT_INT else float(t)
    except ValueError:
        raise ValueError(f"{field}: {t!r} is not a number") from None


def _with_changes(base: Rule, changes: dict, label: str) -> Rule:
    known = {f.name for f in fields(Rule)}
    unknown = sorted(set(changes) - known)
    if unknown:
        raise ValueError(f"unknown rule fields: {unknown}")
    changes = dict(changes)
    changes.setdefault("name", label)
    return replace(base, **changes)


def parse_rules(spec: str) -> list:
    """The ``(label, rule)`` pairs that one ``--rule`` argument stands for."""
    spec = spec.strip()
    if spec.lower().endswith(".json"):
        with open(spec, encoding="utf-8") as fh:
            data = json.load(fh)
        items = data if isinstance(data, list) else [data]
        out = []
        for k, d in enumerate(items, 1):
            if not isinstance(d, dict):
                raise ValueError(f"{spec}: each rule must be a JSON object of fields")
            d = dict(d)
            base_name = d.pop("base", None)
            base = PREDEFINED[_predefined(base_name)] if base_name else Rule()
            if base_name and not d:
                out.append((_predefined(base_name), base))
                continue
            label = str(d.get("name") or f"{Path(spec).stem} #{k}")
            out.append((label, _with_changes(base, d, label)))
        return out
    if ":" in spec:
        base_name, over = spec.split(":", 1)
    elif "=" in spec:
        base_name, over = "", spec
    else:
        base_name, over = spec, ""
    base = PREDEFINED[_predefined(base_name)] if base_name else Rule()
    if not over.strip():
        return [(_predefined(base_name), base)]
    changes = {}
    for part in over.split(","):
        if "=" not in part:
            raise ValueError(f"rule {spec!r}: expected field=value, got {part!r}")
        k, v = part.split("=", 1)
        k = k.strip()
        if k not in {f.name for f in fields(Rule)}:
            raise ValueError(f"rule {spec!r}: unknown field {k!r}")
        changes[k] = _value(k, v)
    label = str(changes.get("name") or spec)
    return [(label, _with_changes(base, changes, label))]


def _predefined(name: str) -> str:
    key = name.strip().upper()
    if key not in PREDEFINED:
        raise ValueError(f"unknown rule {name!r}; predefined rules: {', '.join(PREDEFINED)}")
    return key


def _rules(specs) -> list:
    pairs = []
    for s in specs or ["RESEARCH_15", "SPEC_5"]:
        pairs += parse_rules(s)
    labels = [p[0] for p in pairs]
    if len(set(labels)) != len(labels):
        raise ValueError("two rules have the same name; give each a name (name=...)")
    return pairs


def _indicator_args(p):
    p.add_argument("--limit", type=float, default=15.0, help="duration limit in minutes (default 15)")
    p.add_argument("--theta", type=float, default=65.0, help="MAP threshold in mmHg (default 65)")
    p.add_argument("--at-least", action="store_true",
                   help="indicator is 'at least LIMIT minutes' (default: 'more than LIMIT minutes')")


def _reading_args(p):
    p.add_argument("readings", help="CSV file, one row per reading")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--windows", help="CSV file, one row per case: case, start, end")
    g.add_argument("--span", action="store_true", help="window from each case's first to last reading")
    p.add_argument("--time-unit", choices=sorted(TIME_UNITS), default="s",
                   help="unit of numeric times (default s); ISO date-times are read as such")
    for col, default in (("case", "case"), ("time", "time"), ("map", "map"), ("source", "source"),
                         ("direct", "direct"), ("sbp", "sbp"), ("dbp", "dbp"), ("start", "start"),
                         ("end", "end")):
        p.add_argument(f"--{col}-col", default=default, help=f"column name (default {default})")
    p.add_argument("--source", choices=["art", "cuff"], help="source of every reading when the file has no source column")
    p.add_argument("--source-map", help="translate source labels, for example ABP=art,NIBP=cuff")
    p.add_argument("--delimiter", default=",", help="CSV delimiter (default ,)")
    p.add_argument("--ignore-extra", action="store_true", help="skip readings of cases without a window")


def _read(args):
    return read_cases_csv(
        args.readings, args.windows, span=args.span, case=args.case_col, time=args.time_col,
        value=args.map_col, source=args.source_col, direct=args.direct_col, sbp=args.sbp_col,
        dbp=args.dbp_col, start=args.start_col, end=args.end_col, time_unit=args.time_unit,
        default_source=args.source, source_map=_source_map(args.source_map), delimiter=args.delimiter,
        extra="ignore" if args.ignore_extra else "error")


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="iohbounds", description=(
        "Duration-threshold indicators of intraoperative hypotension under stated computation rules."))
    ap.add_argument("--version", action="version", version=f"iohbounds {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="compute every case under every rule")
    _reading_args(run)
    run.add_argument("--rule", action="append", help="rule (repeatable); see 'iohbounds rules'")
    _indicator_args(run)
    run.add_argument("--theta2", type=float, default=55.0, help="second MAP threshold in mmHg (default 55)")
    run.add_argument("--out", help="write one row per case and rule to this CSV file")
    run.add_argument("--rules-json", help="write the rules used to this JSON file")
    run.add_argument("--methods", action="store_true", help="also print the methods text of each rule")

    bo = sub.add_parser("bounds", help="bounds and classes of every case under stated assumptions")
    _reading_args(bo)
    bo.add_argument("--carry", type=int, action="append",
                    help="level 1 with this carry-forward limit in minutes (repeatable; level 1 without "
                         "carry-forward is always included)")
    bo.add_argument("--rate", type=float, action="append",
                    help="level 2 with this rate in mmHg per minute (repeatable)")
    bo.add_argument("--delta", type=float, default=0.0,
                    help="level 2: tolerance of each reading in mmHg (default 0, exact readings)")
    bo.add_argument("--use", choices=["art", "cuff"],
                    help="use only arterial or only cuff readings for the minute grid (default both)")
    _indicator_args(bo)
    bo.add_argument("--out", help="write one row per case and assumption to this CSV file")
    bo.add_argument("--methods", action="store_true", help="also print the methods text of each assumption")

    de = sub.add_parser("describe", help="print the methods text of rules")
    de.add_argument("--rule", action="append", help="rule (repeatable); default RESEARCH_15 and SPEC_5")
    _indicator_args(de)
    de.add_argument("--json", action="store_true", help="print the rules as JSON instead")

    sub.add_parser("rules", help="list the predefined rules and the fields of a rule")
    return ap


def _source_map(text):
    if not text:
        return None
    out = {}
    for part in text.split(","):
        if "=" not in part:
            raise ValueError(f"--source-map: expected LABEL=art or LABEL=cuff, got {part!r}")
        k, v = part.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def _methods(pairs, args) -> str:
    lines = []
    for label, rule in pairs:
        lines += [f"[{label}]", describe_rule(rule), ""]
    lines += ["[indicator]", describe_indicator(args.limit, args.theta, not args.at_least)]
    return "\n".join(lines)


def _print_agreement(res, labels, out) -> None:
    if len(labels) < 2:
        return
    print("", file=out)
    w = max(len(f"{a} vs {b}") for i, a in enumerate(labels) for b in labels[i + 1:])
    print(f"{'agreement':<{w}}  {'n':>6}  {'same':>6}  {'kappa':>6}  {'same*':>6}  {'kappa*':>6}", file=out)
    for i, a in enumerate(labels):
        for b in labels[i + 1:]:
            s3 = res.agreement(a, b, "separate")
            s2 = res.agreement(a, b, "not_flagged")
            print(f"{a + ' vs ' + b:<{w}}  {s3['n']:>6}  {s3['agreement']:>6.1%}  {s3['kappa']:>6.3f}  "
                  f"{s2['agreement']:>6.1%}  {s2['kappa']:>6.3f}", file=out)
    print("same: cases in the same class; kappa: Cohen's kappa;\n"
          "indeterminate as a class of its own, or (*) counted as not flagged", file=out)


def _bounds(args, out) -> None:
    items = [Assumption(level=1)]
    for c in args.carry or []:
        if c > 0:
            items.append(Assumption(level=1, carry=c))
    for r in args.rate or []:
        items.append(Assumption(level=2, r=r, delta=args.delta))
    if args.use:                      # one source for all: say it once in the heading, not in every label
        items = [replace(a, source=args.use, name=a.label) for a in items]
    labels = [a.label for a in items]
    if len(set(labels)) != len(labels):
        raise ValueError("the same assumption was given twice")
    cases = _read(args)
    res = compare_assumptions(cases, items, limit=args.limit, strict=not args.at_least, theta=args.theta)
    word = "at least" if args.at_least else "more than"
    print(f"iohbounds {__version__}: {len(res.case_ids)} cases, {len(items)} assumption(s); indicator: "
          f"{word} {args.limit:g} minutes below {args.theta:g} mmHg", file=out)
    use = {"art": "arterial readings only", "cuff": "cuff readings only", None: "arterial and cuff readings"}[args.use]
    print(f"minute grid from {use}; r in mmHg per minute" +
          (f"; level 2 readings within {args.delta:g} mmHg" if args.delta else ""), file=out)
    print("", file=out)
    print(res.format_summary("assumption"), file=out)
    _print_agreement(res, labels, out)
    if args.methods:
        print("", file=out)
        for a in items:
            print(f"[{a.label}]\n{a.describe(args.limit, args.theta, not args.at_least)}\n", file=out)
    if args.out:
        res.to_csv(args.out)
        print(f"\nwrote {args.out} (one row per case and assumption)", file=out)


def _run(args, out) -> None:
    pairs = _rules(args.rule)
    cases = _read(args)
    res = compare_rules(cases, {label: rule for label, rule in pairs}, limit=args.limit,
                        strict=not args.at_least, theta=args.theta, theta2=args.theta2)
    word = "at least" if args.at_least else "more than"
    print(f"iohbounds {__version__}: {len(res.case_ids)} cases, {len(pairs)} rule(s); indicator: "
          f"{word} {args.limit:g} minutes below {args.theta:g} mmHg", file=out)
    print("", file=out)
    print(res.format_summary(), file=out)
    _print_agreement(res, [label for label, _ in pairs], out)
    if args.methods:
        print("", file=out)
        print(_methods(pairs, args), file=out)
    if args.out:
        res.to_csv(args.out)
        print(f"\nwrote {args.out} (one row per case and rule)", file=out)
    if args.rules_json:
        with open(args.rules_json, "w", encoding="utf-8") as fh:
            json.dump([rule.to_dict() for _, rule in pairs], fh, indent=2)
        print(f"wrote {args.rules_json}", file=out)


def main(argv=None, out=None) -> int:
    """Run the command line; returns the exit status (0 on success, 1 on a data error)."""
    out = out or sys.stdout
    args = _parser().parse_args(argv)
    try:
        if args.command == "run":
            _run(args, out)
        elif args.command == "bounds":
            _bounds(args, out)
        elif args.command == "describe":
            pairs = _rules(args.rule)
            if args.json:
                print(json.dumps([rule.to_dict() for _, rule in pairs], indent=2), file=out)
            else:
                print(_methods(pairs, args), file=out)
        else:
            for name, rule in PREDEFINED.items():
                print(f"{name}: {rule.name}", file=out)
            print("\nfields: " + ", ".join(f.name for f in fields(Rule)), file=out)
            print("example: --rule 'SPEC_5:carry_min=10,floor_minute=true'", file=out)
    except BrokenPipeError:              # output piped into a program that stopped reading
        try:
            sys.stdout = open(os.devnull, "w")
        except OSError:
            pass
        return 0
    except (ValueError, TypeError, OSError) as e:
        print(f"iohbounds: error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
