import math

import numpy as np

from ch07 import pressure as P


def test_elimination_against_a_library():
    rng = np.random.default_rng(3)
    low, up = -rng.random(8), -rng.random(8)
    dia, rhs = 3 + rng.random(8), rng.random(8)
    full = np.diag(dia) + np.diag(low[1:], -1) + np.diag(up[:-1], 1)
    assert np.allclose(P.tridiagonal(low, dia, up, rhs), np.linalg.solve(full, rhs))


def test_three_cells_by_hand():
    assert np.allclose(P.step([1, 1, 1], 1.0, 2.0), [18 / 13, 15 / 13, 14 / 13])


def test_rise_against_the_series_solution():
    """Slowest wave of the linear equation: 1 - (4/pi) exp(-pi^2 t/4) at the closed end."""
    n, dt, p = 100, 1e-3, [0.0] * 100
    for _ in range(1000):
        p = P.step(p, dt * n * n, 1.0)
    assert abs(p[-1] - (1 - 4 / math.pi * math.exp(-math.pi ** 2 / 4))) < 0.01
