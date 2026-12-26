"""Hand calculations and second routes. A test never writes a file the book prints."""
import math

from ch09 import equilibrium as e


def test_volumetric_by_hand():
    # nothing adsorbed: 2 atm in 100 cm3 spread over 200 cm3 gives 1 atm
    assert abs(e.adsorbed(2, 1, 100, 100, 1)) < 1e-12
    # 24.3 cm3 of gas at 1 atm that vanish are 1 mmol
    v = e.molar_volume()
    assert math.isclose(e.adsorbed(2, 1, 100, 100 - v, 1), 1)


def test_affinity_by_hand():
    # 23638.76 / (8.31446 * 296.15) = 9.6003; e^9.6003 = 14769; x 6.6988e-7 x 101.325
    assert math.isclose(e.affinity("N2", 296.15), 14769 * 6.6988e-7 * 101.325, rel_tol=2e-4)


def test_two_gases_against_rates():
    """Second route: follow the filling of empty sites in time until nothing changes."""
    T, pn, po = 296.15, 5.0, 1.34
    bn, bo, x, y, dt = e.affinity("N2", T), e.affinity("O2", T), 0.0, 0.0, 0.01
    for _ in range(20000):
        free = 1 - x - y
        x, y = x + dt * (bn * pn * free - x), y + dt * (bo * po * free - y)
    a, b = e.loadings(pn, po, T)
    assert math.isclose(x * e.QMAX, a, rel_tol=1e-9) and math.isclose(y * e.QMAX, b, rel_tol=1e-9)


def test_best_affinity_by_search():
    grid = [0.001 * k for k in range(1, 5000)]
    best = max(grid, key=lambda b: e.share(b, 5, 0.8))
    assert math.isclose(best, 1 / math.sqrt(4), abs_tol=0.0011)


def test_heat_balance_closes_by_bisection():
    high, low = (5.0, 1.341), (0.8, 0.2)
    dn, do, dT = e.thermal_swing(high, low)

    def miss(d):
        h, c = e.loadings(*high, e.T0 + d / 2), e.loadings(*low, e.T0 - d / 2)
        return e.HEAT["N2"] * (h[0] - c[0]) + e.HEAT["O2"] * (h[1] - c[1]) - 1000 * e.CP * d
    a, b = 0.0, 60.0
    for _ in range(80):
        m = (a + b) / 2
        a, b = (m, b) if miss(m) > 0 else (a, m)
    assert math.isclose(a, dT, abs_tol=1e-6)


def test_one_kind_of_site_has_constant_selectivity():
    _, alpha = e.two_site(1.0, 0.9, 1.5, 0.9, 0.1)
    assert math.isclose(alpha(0.3), 9) and math.isclose(alpha(1.0), 9)


def test_two_site_set_meets_the_published_numbers():
    m1, b1, bo = e.fit_two_site(3.0, 0.7)
    q, alpha = e.two_site(m1, b1, 3.0 - m1, 0.7, bo)
    assert math.isclose(q(1) - q(.3), 0.589, abs_tol=1e-4)
    assert math.isclose(alpha(1), 6.1, abs_tol=1e-3) and math.isclose(alpha(.3), 9.3, abs_tol=1e-3)


def test_unequal_saturation_lets_selectivity_change():
    """IAST with one-site pure isotherms: constant selectivity needs one common qmax."""
    def alpha(P, qn, bn, qo, bo, yn=0.79):
        lo, hi = 1e-12, 50.0                    # common spreading pressure
        for _ in range(200):
            s = (lo + hi) / 2
            x = yn * P * bn / math.expm1(s / qn) + (1 - yn) * P * bo / math.expm1(s / qo)
            lo, hi = (s, hi) if x > 1 else (lo, s)
        xn = yn * P * bn / math.expm1(s / qn)
        return xn / (1 - xn) / (yn / (1 - yn))
    assert math.isclose(alpha(.3, 2.3, 1, 2.3, .1), 10, rel_tol=1e-6)
    assert math.isclose(alpha(1., 2.3, 1, 2.3, .1), 10, rel_tol=1e-6)
    assert abs(alpha(.3, 3.70, 10, 9.80, .263) - 9.3) < .1
    assert abs(alpha(1., 3.70, 10, 9.80, .263) - 6.1) < .1


def test_equal_saturation_is_needed_for_thermodynamics():
    """dqN/dlnpO = dqO/dlnpN holds for the extended model with one qmax."""
    T, h, pn, po = 296.15, 1e-5, 3.0, 0.8
    left = (e.loadings(pn, po * math.exp(h), T)[0] - e.loadings(pn, po * math.exp(-h), T)[0]) / (2 * h)
    right = (e.loadings(pn * math.exp(h), po, T)[1] - e.loadings(pn * math.exp(-h), po, T)[1]) / (2 * h)
    assert math.isclose(left, right, rel_tol=1e-6)
