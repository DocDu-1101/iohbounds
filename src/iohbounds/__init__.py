"""iohbounds: intraoperative hypotension indicators from intermittent blood-pressure records.

The package computes duration-threshold indicators of intraoperative hypotension (such as
"more than 15 cumulative minutes with mean arterial pressure below 65 mmHg") under stated
computation rules and says when a gappy record cannot decide the indicator.

Main entry points
-----------------
make_readings, map_from_pressures   build the readings of one case
Rule, RESEARCH_15, SPEC_5           computation rules
coverage, exposure, classify        coverage, exposure measures and three-way classification
minute_grid                         one value per minute, nan where nothing was recorded
schedules, synth                    simulated recording schedules and synthetic traces
"""
from . import schedules, synth
from .coverage import RESEARCH_15, SPEC_5, Rule, Segments, coverage, max_overlay
from .exposure import FLAG, INDET, NOFLAG, Exposure, classify, exposure, summarize
from .grid import minute_grid, observed_fraction
from .readings import Readings, clean, collapse, make_readings, map_from_pressures

__version__ = "0.1.0.dev0"

__all__ = [
    "Readings", "make_readings", "map_from_pressures", "clean", "collapse",
    "Rule", "RESEARCH_15", "SPEC_5", "Segments", "coverage", "max_overlay",
    "Exposure", "exposure", "summarize", "classify", "FLAG", "NOFLAG", "INDET",
    "minute_grid", "observed_fraction", "schedules", "synth", "__version__",
]
