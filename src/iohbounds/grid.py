"""Minute grids: one value per minute of the window, ``nan`` where nothing was recorded.

A grid holds what was *recorded* in each minute; it does not carry values forward.
Carry-forward is a computation rule (:mod:`iohbounds.coverage`) or, on the assumption ladder
(:mod:`iohbounds.ladder`), level 1 with ``carry > 1``. Minute grids are the input of the
ladder and of :mod:`iohbounds.exact`, and the output of the simulated schedules in
:mod:`iohbounds.schedules`.
"""
from __future__ import annotations

import math

import numpy as np

from .readings import MAP_HI, MAP_LO, Readings, clean, collapse


def minute_grid(readings: Readings, ws: float, we: float, source: str | None = None,
                lo: float = MAP_LO, hi: float = MAP_HI) -> np.ndarray:
    """Minute grid of the window ``[ws, we)`` (seconds).

    Minute ``k`` covers ``[ws + 60k, ws + 60(k + 1))``; its value is the median of the
    readings in it (after cleaning and, at each time point, using direct MAP values when any
    exist). ``source`` restricts the readings to ``"art"`` or ``"cuff"``; ``None`` uses both.
    The grid has ``ceil((we - ws) / 60)`` minutes.

    >>> from iohbounds import make_readings
    >>> minute_grid(make_readings([0, 30, 150], [70, 72, 60]), 0, 240).tolist()
    [71.0, nan, 60.0, nan]
    """
    if not we > ws:
        raise ValueError("the window end must be after its start")
    n = int(math.ceil((we - ws) / 60.0 - 1e-9))
    g = np.full(n, np.nan)
    r = clean(readings, lo, hi)
    if source is not None:
        r = r.select(r.source == source)
    r = r.select((r.t >= ws) & (r.t < we))
    if len(r) == 0:
        return g
    r = collapse(r, by_source=False)
    k = np.floor((r.t - ws) / 60.0).astype(int)
    for m in np.unique(k):
        g[m] = float(np.median(r.value[k == m]))
    return g


def observed_fraction(grid: np.ndarray) -> float:
    """Share of minutes of a grid that hold a recorded value."""
    grid = np.asarray(grid, float)
    return float(np.mean(~np.isnan(grid))) if grid.size else float("nan")
