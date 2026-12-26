import math

import numpy as np

from ch07 import front as F


def test_cells_are_tanks_in_series():
    """The integrated cell equations and the closed formula were written separately."""
    t = np.array([5.0, 10.0, 15.0])
    _, y = F.run(20, 1.0, 0.1, 15.0, 0.0, "upwind", t)
    assert np.allclose(y[-1], F.tanks(t, 20, 10.0), atol=1e-6)
    n, x = 3, 2.0                                     # hand: 1 - e^-x (1 + x + x^2/2)
    assert math.isclose(F.tanks(x / 3, n, 1.0), 1 - math.exp(-x) * (1 + x + x * x / 2))


def test_every_face_rule_keeps_the_mass():
    rng = np.random.default_rng(1)
    c = rng.random(30)
    for face in ("upwind", "central", "limited"):
        r = F.rate(c, 0.1, 0.02, 1e-4, face)
        assert math.isclose(r.sum() * 0.02, 0.1 * (1 - c[-1]), abs_tol=1e-12)


def test_front_solves_the_equation():
    """Difference quotients put into dc/dt + v dc/dz = D d2c/dz2."""
    v, D, h = 0.1, 1e-3, 1e-4
    f = lambda z, t: F.spread_front(z, t, v, D)       # noqa: E731
    for z in (0.3, 0.5, 0.6):
        dt = (f(z, 5 + h) - f(z, 5 - h)) / (2 * h)
        dz = (f(z + h, 5) - f(z - h, 5)) / (2 * h)
        dd = (f(z + h, 5) - 2 * f(z, 5) + f(z - h, 5)) / h ** 2
        assert abs(dt + v * dz - D * dd) < 1e-5


def test_time_step_changes_the_spreading():
    for co in (0.25, 0.5):
        for s, k in (("explicit", 1 - co), ("implicit", 1 + co)):
            w = F.width(F.euler_run(100, 1.0, 0.1, co, 5.0, s), 0.01) / (0.1 * 0.01 * 5)
            assert abs(w - k) < 0.01


def test_answer_reached_by_three_roads():
    D = 1.01e-4
    a = F.arrival(lambda t: F.spread_front(1.0, t, 0.1, D), .01, 10)
    assert abs(a - F.arrival_run(200, 1.0, 0.1, D, "limited")) < 0.03
    assert abs(a - F.arrival(lambda t: F.tanks(t, 495, 10), .01, 10)) < 0.03
