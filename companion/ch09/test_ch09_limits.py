"""Hand calculations and second routes for ch09_limits.py."""
import math

from ch09 import ch09_limits as lim
from ch09 import equilibrium as e
from ch09 import formulas as f


def test_pressure_fixes_the_boltzmann_constant():
    """Momentum given to a wall, summed over speeds with an exponent beta that is not 1/kT:
    the pressure is n/beta, so only beta = 1/kT gives the ideal gas law."""
    m, beta, n = 4.65e-26, 1 / 3.0e-21, 1e25          # kT would be 3.0e-21 J (217 K)
    speeds = [k + .5 for k in range(5000)]
    w = [math.exp(-beta * m * v * v / 2) for v in speeds]
    p = n * sum(2 * m * v * v * q for v, q in zip(speeds, w)) / (2 * sum(w))
    assert math.isclose(p, n / beta, rel_tol=1e-4)


def test_measured_alpha_by_hand():
    row = lim.rows("mixture_points.csv")[0]
    assert math.isclose(lim.measured_alpha(row), (1.827 / .080) / (.818 / .182), rel_tol=1e-9)


def test_pair_is_the_model_of_the_chapter():
    b = e.affinity("N2", e.T0), e.affinity("O2", e.T0)
    for p in (lim.HIGH, lim.LOW):
        for x, y in zip(lim.pair(*b, p), e.loadings(*p, e.T0)):
            assert math.isclose(x, y, rel_tol=1e-12)


def test_bisection_agrees_with_the_passes():
    a, b = lim.swing(), e.thermal_swing(lim.HIGH, lim.LOW)
    assert math.isclose(a[2], b[2], abs_tol=1e-6)


def test_mass_by_two_balances():
    """Net removal per kg against more feed air: argon and N2 of the product differ slightly."""
    dn, do, _ = lim.swing()
    share = do / (dn * e.YO / e.YN)
    assert math.isclose(lim.bed_mass(dn, do), 30 * f.removal() / dn / (1 - share), rel_tol=1e-9)
    more = .93 / e.YO / (1 - share)
    exact = more * e.YN - (.07 - more * f.YAR)
    assert math.isclose(30 * exact / dn, lim.bed_mass(dn, do), rel_tol=0.005)


def test_factor_of_the_passes():
    """Distance from the answer is multiplied by about -kappa in a pass."""
    d1 = f.swing_map(0)[2]
    k = 1 - f.swing_map(d1)[2] / d1
    ans = lim.swing()[2]
    for d in (10.0, 12.0, 16.0):
        assert abs((f.swing_map(d)[2] - ans) / (d - ans) + k) < 0.05


def test_loss_from_selectivity():
    """Lost share written with alpha and the N2 loadings only (eq-ch09-loss-alpha)."""
    air = e.YO / e.YN
    for bn, bo, low in ((1.0023, .0888, (.8, .2)), (.5, .0888, (.8, .2)), (1.0023, .334, (.9, .1))):
        h, c = lim.pair(bn, bo, lim.HIGH)[0], lim.pair(bn, bo, low)[0]
        want = bo / bn * (h - c * low[1] / low[0] / air) / (h - c)
        assert math.isclose(lim.loss(bn, bo, low=low)[2], want, rel_tol=1e-9)
    assert math.isclose(lim.loss(1.0023, .0888, low=(.8, .8 * air))[2], .0888 / 1.0023, rel_tol=1e-9)
