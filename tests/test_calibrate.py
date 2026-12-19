import numpy as np
import pytest

from iohbounds import crc_choose


def test_crc_choose_picks_smallest_safe_value():
    loss = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 0], [1, 0, 0]] * 25)
    # mean losses 0.75, 0.25, 0; adjusted 100/101*risk + 1/101
    assert crc_choose(loss, [1.0, 2.0, 4.0], alpha=0.3) == 2.0
    assert crc_choose(loss, [1.0, 2.0, 4.0], alpha=0.2) == 4.0


def test_crc_choose_none_when_nothing_qualifies():
    loss = np.ones((10, 3))
    assert crc_choose(loss, [1, 2, 3], alpha=0.05) is None


def test_crc_choose_small_n_penalty():
    # with n = 9 the B/(n+1) term alone is 0.1, so alpha = 0.05 is impossible even at zero loss
    loss = np.zeros((9, 2))
    assert crc_choose(loss, [1, 2], alpha=0.05) is None
    assert crc_choose(loss, [1, 2], alpha=0.1) == 1


def test_crc_choose_rejects_bad_input():
    with pytest.raises(ValueError):
        crc_choose(np.array([[0, 1]]), [1, 2], alpha=0.5)  # increasing loss
    with pytest.raises(ValueError):
        crc_choose(np.zeros((3, 2)), [1, 2, 3], alpha=0.5)  # shape mismatch
