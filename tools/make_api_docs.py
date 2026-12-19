"""Write docs/api.md from the docstrings of the public functions and classes.

Usage:  python tools/make_api_docs.py            (writes docs/api.md)
        python tools/make_api_docs.py --check    (exit 1 if docs/api.md is out of date)

tests/test_api_docs.py runs the check, so the reference cannot drift from the code.
"""
import dataclasses
import importlib
import inspect
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "api.md"

MODULES = [
    ("readings", ["Readings", "make_readings", "map_from_pressures", "clean", "drop_spikes",
                  "running_median", "filter_artifacts", "in_window", "collapse", "MAP_LO", "MAP_HI"]),
    ("coverage", ["Rule", "RESEARCH_15", "SPEC_5", "coverage", "coverage_with_values", "used_points",
                  "Segments", "carry_segments", "max_overlay", "window_medians"]),
    ("exposure", ["exposure", "Exposure", "classify", "summarize", "THETA", "THETA2", "LIMIT"]),
    ("compare", ["compare_rules", "Comparison", "cohen_kappa", "CLASSES"]),
    ("describe", ["describe_rule", "describe_indicator"]),
    ("tables", ["read_cases_csv", "cases_from_columns", "parse_times", "MISSING", "TIME_UNITS"]),
    ("grid", ["minute_grid", "observed_fraction"]),
    ("assumptions", ["Assumption", "Bounds", "bounds", "compare_assumptions"]),
    ("ladder", ["level1_bounds", "level2_bounds", "level2_bounds_delta", "level3_prob",
                "level3_prob_ou", "fit_ar1", "decide", "decide_prob", "gap_envelopes", "nan_runs",
                "THETA", "LIMIT"]),
    ("exact", ["dp_bounds", "interval_bounds", "twopass_envelopes", "twopass_bounds",
               "hybrid_bounds"]),
    ("calibrate", ["crc_choose"]),
    ("schedules", ["fixed_interval", "random_intervals", "random_start", "donor_pattern", "mask",
                   "margin_schedule", "readings_per_hour", "EXAMPLE_INTERVALS"]),
    ("synth", ["synthetic_case", "minutes_to_readings", "SCENARIOS"]),
    ("cli", ["main", "parse_rules"]),
]


def rst_to_md(text: str) -> str:
    """Docstring markup to Markdown: roles, double backquotes, section underlines, examples."""
    text = re.sub(r":(?:func|class|mod|meth|data|attr):`~[\w.]*?\.?(\w+)`", r"`\1`", text)
    text = re.sub(r":(?:func|class|mod|meth|data|attr):`([^`]+)`", r"`\1`", text)
    text = text.replace("``", "`")
    lines = text.splitlines()
    out, i, in_ex, in_sec = [], 0, False, False
    while i < len(lines):
        ln = lines[i]
        if not in_ex and i + 1 < len(lines) and ln.strip() and re.fullmatch(r"\s*-{3,}\s*", lines[i + 1]):
            out += [f"**{ln.strip()}**", ""]
            in_sec = True
            i += 2
            continue
        m = re.fullmatch(r"(\w+) : (.+)", ln) if in_sec else None
        if m:
            desc = []
            i += 1
            while i < len(lines) and lines[i].startswith("    "):
                desc.append(lines[i].strip())
                i += 1
            out.append(f"- `{m.group(1)}` ({m.group(2)}): " + " ".join(desc))
            continue
        if not ln.strip():
            in_sec = False
        if not in_ex and ln.lstrip().startswith(">>>"):
            out.append("```python")
            in_ex = True
        if in_ex and not ln.strip():
            out.append("```")
            in_ex = False
        out.append(ln)
        i += 1
    if in_ex:
        out.append("```")
    return "\n".join(out).strip()


def constant_note(mod, name: str) -> str:
    """The ``#:`` comment above ``NAME =`` in the module source, if any."""
    src = Path(inspect.getsourcefile(mod)).read_text(encoding="utf-8").splitlines()
    for k, ln in enumerate(src):
        if re.match(rf"^{name}\s*=", ln):
            notes = []
            j = k - 1
            while j >= 0 and src[j].startswith("#:"):
                notes.insert(0, src[j][2:].strip())
                j -= 1
            return " ".join(notes)
    return ""


def show_default(v, mod) -> str:
    for k, obj in vars(mod).items():
        if obj is v and k.isupper() and not isinstance(v, (bool, int, float, str, type(None))):
            return k
    if dataclasses.is_dataclass(v) and not isinstance(v, type):
        return show_rule(v)
    return repr(v)


def show_rule(r) -> str:
    changed = [f"{f.name}={getattr(r, f.name)!r}" for f in dataclasses.fields(r)
               if getattr(r, f.name) != f.default]
    return f"{type(r).__name__}({', '.join(changed)})"


def signature(obj, mod, name: str) -> str:
    parts = []
    sig = inspect.signature(obj)
    star = False
    for p in sig.parameters.values():
        if p.name in ("self", "cls"):
            continue
        if p.kind is p.KEYWORD_ONLY and not star:
            parts.append("*")
            star = True
        if p.kind is p.VAR_POSITIONAL:
            parts.append(f"*{p.name}")
            star = True
            continue
        if p.kind is p.VAR_KEYWORD:
            parts.append(f"**{p.name}")
            continue
        parts.append(p.name if p.default is p.empty else f"{p.name}={show_default(p.default, mod)}")
    return f"{name}({', '.join(parts)})"


def document(mod, name: str) -> list:
    obj = getattr(mod, name)
    if inspect.isclass(obj):
        out = [f"### class `{name}`", "", rst_to_md(inspect.getdoc(obj) or "")]
        if dataclasses.is_dataclass(obj):
            flds = [f"`{f.name}`" + ("" if f.default is dataclasses.MISSING else
                                     f" = `{show_default(f.default, mod)}`") for f in dataclasses.fields(obj)]
            out += ["", "Fields: " + ", ".join(flds) + "."]
        for k, m in obj.__dict__.items():
            if k.startswith("_"):
                continue
            if isinstance(m, property):
                out += ["", f"#### `{name}.{k}`", "", rst_to_md(inspect.getdoc(m) or "")]
            elif isinstance(m, (classmethod, staticmethod)) or inspect.isfunction(m):
                f = getattr(obj, k)
                out += ["", f"#### `{name}.{signature(f, mod, k)}`", "", rst_to_md(inspect.getdoc(f) or "")]
        return out
    if callable(obj):
        return [f"### `{signature(obj, mod, name)}`", "", rst_to_md(inspect.getdoc(obj) or "")]
    if dataclasses.is_dataclass(obj):
        shown = show_rule(obj)
    elif isinstance(obj, (set, frozenset)):          # sorted: set order depends on hashing
        shown = f"{type(obj).__name__}({{{', '.join(sorted(repr(x) for x in obj))}}})"
    else:
        shown = repr(obj)
    note = constant_note(mod, name)
    return [f"### `{name}`", "", f"`{name} = {shown}`" + (f"  \n{note}" if note else "")]


def build() -> str:
    sys.path.insert(0, str(ROOT / "src"))
    import iohbounds
    lines = ["# API reference", "",
             f"iohbounds {iohbounds.__version__}. This page is written from the docstrings by "
             "`tools/make_api_docs.py`, and a test checks that it is current. The examples in it are "
             "run by the test suite from the modules themselves. Everything listed under "
             "`iohbounds.<module>` that also appears in `iohbounds.__all__` can be imported from "
             "`iohbounds` directly.", "", "## Modules", ""]
    for m, _ in MODULES:
        lines.append(f"- [`iohbounds.{m}`](#iohbounds{m})")
    for m, names in MODULES:
        mod = importlib.import_module(f"iohbounds.{m}")
        lines += ["", f"## iohbounds.{m}", "", rst_to_md(inspect.getdoc(mod) or "")]
        for n in names:
            lines += [""] + document(mod, n)
    return "\n".join(lines).rstrip() + "\n"


def main(argv):
    text = build()
    if "--check" in argv:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != text:
            print("docs/api.md is out of date: run python tools/make_api_docs.py")
            return 1
        return 0
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
