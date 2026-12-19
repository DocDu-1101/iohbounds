"""Choosing a ladder parameter with a finite-sample guarantee (conformal risk control).

Level 2 needs a rate bound ``r`` and level 3 a confidence level. Instead of guessing, the
parameter can be chosen on *calibration* cases whose full record is known (for example
near-complete arterial records), so that the expected loss on a new, exchangeable case is
at most ``alpha`` (Angelopoulos et al., conformal risk control). The loss must be bounded
by ``B`` and non-increasing along the parameter grid, for example "1 if the decision is
wrong, 0 if it is right or indeterminate" along a grid of increasingly cautious settings.
"""
from __future__ import annotations

import numpy as np


def crc_choose(loss_matrix, grid, alpha, B=1.0):
    """Smallest grid value whose adjusted calibration risk is at most ``alpha``.

    ``loss_matrix[i, j]`` is the loss of calibration case ``i`` at ``grid[j]`` and must be
    non-increasing in ``j``. The chosen value satisfies
    ``n / (n + 1) * mean_loss + B / (n + 1) <= alpha``. Returns ``None`` when no grid value
    qualifies.

    >>> import numpy as np
    >>> loss = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 0], [1, 0, 0]] * 25)
    >>> crc_choose(loss, np.array([1.0, 2.0, 4.0]), alpha=0.3)
    2.0
    """
    loss_matrix = np.asarray(loss_matrix, float)
    grid = np.asarray(grid)
    if loss_matrix.ndim != 2 or loss_matrix.shape[1] != grid.size:
        raise ValueError("loss_matrix must have one column per grid value")
    if np.any(np.diff(loss_matrix, axis=1) > 1e-12):
        raise ValueError("losses must be non-increasing along the grid")
    n = loss_matrix.shape[0]
    risk = loss_matrix.mean(axis=0)
    ok = (n / (n + 1)) * risk + B / (n + 1) <= alpha
    if not ok.any():
        return None
    return grid[int(np.argmax(ok))].item()
