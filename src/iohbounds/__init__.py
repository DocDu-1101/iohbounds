"""iohbounds: intraoperative hypotension indicators from intermittent blood-pressure records.

The package computes duration-threshold indicators of intraoperative hypotension (such as
"more than 15 cumulative minutes with mean arterial pressure below 65 mmHg") under stated
computation rules, says when a gappy record cannot decide the indicator, and gives exact
bounds under explicit assumptions about the unrecorded time.

Main entry points
-----------------
make_readings, map_from_pressures   build the readings of one case
Rule, RESEARCH_15, SPEC_5           computation rules
coverage, exposure, classify        coverage, exposure measures and three-way classification
compare_rules                       several rules on the same cases: shares and agreement
describe_rule, describe_indicator   methods text written from a rule (also Rule.describe)
read_cases_csv, cases_from_columns  cases from long-format tables (one row per reading)
drop_spikes, running_median         optional artifact handling (also available as Rule fields)
minute_grid                         one value per minute, nan where nothing was recorded
Assumption, compare_assumptions     bounds and classes under stated assumptions (levels 1 and 2)
ladder                              level 1-3 bounds and decisions on a minute grid
exact                               exact whole-record bounds (any per-minute indicator, tolerance)
crc_choose                          parameter choice by conformal risk control
schedules, synth                    simulated recording schedules and synthetic traces

The command line (``iohbounds run``, ``iohbounds describe``, ``iohbounds rules``) is in
:mod:`iohbounds.cli`.
"""
from . import exact, ladder, schedules, synth
from .assumptions import Assumption, Bounds, bounds, compare_assumptions
from .calibrate import crc_choose
from .compare import CLASSES, Comparison, cohen_kappa, compare_rules
from .coverage import RESEARCH_15, SPEC_5, Rule, Segments, coverage, max_overlay
from .describe import describe_indicator, describe_rule
from .exposure import FLAG, INDET, NOFLAG, Exposure, classify, exposure, summarize
from .grid import minute_grid, observed_fraction
from .readings import (Readings, clean, collapse, drop_spikes, filter_artifacts, make_readings,
                       map_from_pressures, running_median)
from .tables import cases_from_columns, parse_times, read_cases_csv

__version__ = "0.3.0"

__all__ = [
    "Readings", "make_readings", "map_from_pressures", "clean", "collapse",
    "drop_spikes", "running_median", "filter_artifacts",
    "Rule", "RESEARCH_15", "SPEC_5", "Segments", "coverage", "max_overlay",
    "Exposure", "exposure", "summarize", "classify", "FLAG", "NOFLAG", "INDET",
    "compare_rules", "Comparison", "cohen_kappa", "CLASSES",
    "describe_rule", "describe_indicator", "cases_from_columns", "read_cases_csv", "parse_times",
    "Assumption", "Bounds", "bounds", "compare_assumptions",
    "minute_grid", "observed_fraction", "ladder", "exact", "crc_choose", "schedules", "synth",
    "__version__",
]
