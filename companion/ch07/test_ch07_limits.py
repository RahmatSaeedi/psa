import math

import numpy as np

from ch07 import bed as W
from ch07 import ch07_limits as Z
from ch07 import front as F


def test_chain_needs_half_the_step_of_one_tank():
    """The factor 1 - 2 Co of an alternating deviation, put into one explicit step."""
    e = 1e-3 * (-1.0) ** np.arange(40)
    for co in (0.4, 1.0, 1.2):
        new = e + co * F.rate(e, 1.0, 1.0, 0.0, "upwind", 0.0)
        assert np.allclose(new[1:], (1 - 2 * co) * e[1:])
    assert Z.chain(100, 1.0, 300)[0] <= 1 + 1e-12
    assert Z.chain(100, 1.2, 300)[0] > 1e9


def test_limited_face_needs_half_a_courant_number():
    rng = np.random.default_rng(5)
    for _ in range(200):                               # any profile between 0 and 1
        c = rng.random(12)
        new = c + 0.5 * F.rate(c, 1.0, 1.0, 0.0, "limited")
        assert new[:-1].min() >= -1e-12 and new[:-1].max() <= 1 + 1e-12
    assert Z.chain(100, 0.6, 100, "limited")[0] > 1.1


def test_pressure_rise_of_a_small_jump_is_the_linear_one():
    """Series solution: share = 1 - (4/pi) exp(-pi^2 D t / 4 L^2)."""
    D = 0.0017 ** 2 * 0.4 ** 3 / (150 * 0.36) * 1e5 / (1.8e-5 * 0.4)
    t = -math.log((1 - 0.86) * math.pi / 4) * 4 / (math.pi ** 2 * D)
    assert abs(Z.rise_time(10.0, False) - t) < 0.02 * t


def test_storage_slope_is_the_derivative_of_the_isotherm():
    p, h, RT = 1e5, 10.0, W.R * W.T
    num = (W.loading((p + h) / RT) - W.loading((p - h) / RT)) / (2 * h)
    assert math.isclose(num, Z.slope_pressure(p), rel_tol=1e-6)


def test_step_limit_with_axial_dispersion():
    co, w = 10 / 12.02, 1.01 / 12.02                   # Co + 2 w = 1
    assert abs(co + 2 * w - 1) < 1e-12
    assert Z.chain(100, co, 400, w=w)[0] <= 1 + 1e-9
    assert Z.chain(100, 1.2 * co, 400, w=1.2 * w)[0] > 100
