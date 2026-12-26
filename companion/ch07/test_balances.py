import math

from ch07 import balances as B


def test_filling_formula_against_small_portions():
    """Second route: energy is counted portion by portion, no formula for T."""
    for p0, gamma in ((1e5, 1.4), (3e5, 1.4), (1e5, 1.67)):
        a = B.filled_temperature(6e5, p0, 280, 300, gamma)
        assert abs(a - B.filled_by_steps(6e5, p0, 280, 300, gamma)) < 0.05


def test_filling_limits():
    assert math.isclose(B.filled_temperature(6e5), 1.4 * B.T0)
    assert math.isclose(B.filled_temperature(1e5, 1e5), B.T0)


def test_tank_by_hand_and_by_many_steps():
    assert math.isclose(B.tank(math.log(2), 1, 1, 0), 0.5)
    assert abs(B.march(B.explicit, 1e-4)[-1] - math.exp(-1)) < 1e-4
    assert abs(B.march(B.implicit, 1e-4)[-1] - math.exp(-1)) < 1e-4


def test_order_and_stability():
    err = [abs(B.march(B.explicit, h)[-1] - math.exp(-1)) for h in (0.02, 0.01)]
    assert 1.9 < err[0] / err[1] < 2.1
    assert abs(B.march(B.explicit, 2.1, 210)[-1]) > 100
    assert 0 < B.march(B.implicit, 50, 500)[-1] < 1e-10
