"""The example scripts run and print what the documentation says."""
import runpy
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def test_quickstart_runs(capsys):
    runpy.run_path(str(EXAMPLES / "quickstart.py"), run_name="__main__")
    assert "indeterminate" in capsys.readouterr().out


def test_plot_coverage_writes_the_figure(tmp_path, capsys, monkeypatch):
    pytest.importorskip("matplotlib")
    monkeypatch.setattr(sys, "argv", ["plot_coverage.py", str(tmp_path)])
    runpy.run_path(str(EXAMPLES / "plot_coverage.py"), run_name="__main__")
    out = capsys.readouterr().out
    assert "RESEARCH_15: H = 21 min, U = 9 min, flagged" in out
    assert "SPEC_5: H = 11 min, U = 19 min, indeterminate" in out
    assert (tmp_path / "coverage_two_rules.pdf").stat().st_size > 1000
    assert (tmp_path / "coverage_two_rules.png").stat().st_size > 1000
