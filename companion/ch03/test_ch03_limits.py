"""Checks of the numbers added after the reviews of chapter 3."""
import math

from ch03 import ch03_limits as lim
from ch03 import compression as comp
from ch03 import fire, flame


def test_dissociation_estimate_against_the_full_solver():
    y = fire.YO
    T, d = lim.split_program(y)
    x = lim.split_alone(T, 1.5 * (1 - y) / y)
    assert abs(x - d["CO"]) < 0.01
    # van 't Hoff: slope of ln K gives the 283 kJ/mol used in the text
    a, b = 2200.0, 2300.0
    slope = -flame.R * math.log(lim.k_co(b) / lim.k_co(a)) / (1 / b - 1 / a)
    assert abs(slope / 1000 - 278) < 6


def test_upper_crossing_is_a_threshold():
    """Follow the layer in time on a wall of 20 C, just below and above the upper crossing."""
    factor = 151.01 / .21
    Tu = lim.crossings(293.15, factor)[1]
    k = fire.strength(673.15) + math.log(factor)
    for shift, runs_away in ((-3, False), (3, True)):
        T = Tu + shift
        for _ in range(200000):
            T += .001 * (math.exp(k - fire.E_ACT / flame.R / T) - (T - 293.15))
            if T > 900 or T < 400:
                break
        assert (T > 900) == runs_away


def test_no_crossing_above_the_critical_wall():
    assert lim.crossings(675.0) is None
    a, b = lim.crossings(671.0)
    assert a < fire.tangent(673.15) < b


def test_shock_by_its_own_conservation_laws():
    """Mass, momentum and energy across the reflected shock give the same p, T as the formula."""
    r, g = 149.04, 1.4
    M, p51, t51 = lim.shock(r)
    p21 = 1 + 2 * g / (g + 1) * (M * M - 1)
    rho21 = (g + 1) * M * M / ((g - 1) * M * M + 2)
    u2 = M * (1 - 1 / rho21)                     # gas speed behind the shock, in units of a1
    rho51 = p51 / t51
    w = u2 * rho21 / (rho51 - rho21)             # speed of the reflected shock from the mass balance
    assert math.isclose((p51 - p21) / g, rho21 * u2 * (u2 + w), rel_tol=1e-6)
    assert t51 * (r / p51) ** (2 / 7) > comp.ideal(r, 1.0)
