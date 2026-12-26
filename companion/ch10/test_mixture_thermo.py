"""Hand calculations and second routes. A test never writes a file the book prints."""
import math

import numpy as np

from ch10 import mixture_thermo as m

N, O = [(3.8782, 0.3170)], [(5.1227, 0.03485)]
SN, SO = [(2.78, .5223), (2.1817, .0341)], [(2.78, .03659), (2.1817, .03659)]


def test_entropy_by_counting():
    """R ln 2 per mole against the count of positions: ln of 2^N, N molecules in cells."""
    cells, molecules = 10_000, 50
    count = molecules * (math.log(2 * cells) - math.log(cells))
    assert math.isclose(count / molecules, math.log(2))
    # reversible work in 100000 small steps of volume
    v = np.linspace(1, 2, 100_001)
    assert math.isclose(np.sum((v[1:] - v[:-1]) / ((v[1:] + v[:-1]) / 2)), math.log(2), rel_tol=1e-9)


def test_potential_is_the_integral_of_q_dp_over_p():
    p = np.linspace(1e-9, 4, 200_001)
    f = m.loading(SN, p) / p
    area = float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(p)))
    assert math.isclose(area, m.potential(SN, 4), rel_tol=1e-6)


def test_equal_saturation_gives_extended_langmuir():
    a, b = [(2.29, 1.0)], [(2.29, .1)]
    x = m.iast(a, b, 3, .8)
    y = m.extended(a, b, 3, .8)
    assert math.isclose(x[0], y[0], rel_tol=1e-9) and math.isclose(x[1], y[1], rel_tol=1e-9)


def reciprocity(f, pn=2.0, po=1.5, h=1e-4):
    left = (f(pn, po * math.exp(h))[0] - f(pn, po * math.exp(-h))[0]) / (2 * h)
    right = (f(pn * math.exp(h), po)[1] - f(pn * math.exp(-h), po)[1]) / (2 * h)
    return left, right


def test_reciprocity_holds_for_iast_and_shared_sites_only():
    for f in (lambda a, b: m.iast(N, O, a, b)[:2], lambda a, b: m.two_site(SN, SO, a, b)):
        u, v = reciprocity(f)
        assert u < 0 and math.isclose(u, v, rel_tol=1e-5)
    u, v = reciprocity(lambda a, b: m.extended(N, O, a, b))
    assert math.isclose(v / u, 5.1227 / 3.8782, rel_tol=1e-6)


def test_order_of_filling_step_by_step():
    """Closed form of the two routes against small steps of ln p."""
    def leg(f, a, b, gas, n=20_000):
        t = np.linspace(0, 1, n + 1)
        p = [np.exp(np.log(a[k]) + t * (np.log(b[k]) - np.log(a[k]))) for k in (0, 1)]
        q = f(*p)[gas]
        x = np.log(p[gas])
        return float(np.sum((q[1:] + q[:-1]) / 2 * np.diff(x)))
    e = 1e-9
    for f, same in ((lambda a, b: m.extended(N, O, a, b), False), (lambda a, b: m.two_site(SN, SO, a, b), True)):
        first_n = leg(f, (e, e), (4, e), 0) + leg(f, (4, e), (4, 4), 1)
        first_o = leg(f, (e, e), (e, 4), 1) + leg(f, (e, 4), (4, 4), 0)
        if same:
            assert math.isclose(first_n, first_o, rel_tol=1e-6)
        else:
            r = m.routes(N, O, 4, 4)
            assert math.isclose(first_n, r[0], rel_tol=1e-6) and math.isclose(first_o, r[1], rel_tol=1e-6)
            assert first_o - first_n > .08


def test_iast_against_direct_newton_on_two_unknowns():
    """Second route: unknown reference pressures, two equations, plain fixed iteration."""
    from scipy.optimize import fsolve
    pn, po = 3.272, .728
    u = fsolve(lambda z: [m.potential(N, z[0]) - m.potential(O, z[1]), pn / z[0] + po / z[1] - 1], [3.3, 20])
    a = m.iast(N, O, pn, po)
    assert math.isclose(u[0], a[2][1], rel_tol=1e-6) and math.isclose(u[1], a[2][2], rel_tol=1e-6)
    # total loading from the derivative of phi at constant composition of the gas
    h = 1e-5
    d = (m.iast(N, O, pn * math.exp(h), po * math.exp(h))[2][0] - m.iast(N, O, pn * math.exp(-h), po * math.exp(-h))[2][0]) / (2 * h)
    assert math.isclose(d, a[0] + a[1], rel_tol=1e-5)


def test_two_kinds_of_sites_by_random_filling():
    """Independent route: molecules arrive on and leave single sites at random."""
    rng = np.random.default_rng(1)
    pn, po, q = 3.272, .728, [0., 0.]
    for (mk, bn), (_, bo) in zip(SN, SO):
        x, y = bn * pn, bo * po
        state = np.zeros(400_000, int)         # every site starts empty
        for _ in range(20):                    # sweeps of arrivals and departures
            r = rng.random(state.size) * (1 + x + y)
            go = state > 0
            leave = go & (r < 1)
            fill = ~go
            state[leave] = 0
            state[fill] = np.where(r[fill] < x, 1, np.where(r[fill] < x + y, 2, 0))
        q[0] += mk * np.mean(state == 1)
        q[1] += mk * np.mean(state == 2)
    a = m.two_site(SN, SO, pn, po)
    assert math.isclose(q[0], a[0], rel_tol=.01) and math.isclose(q[1], a[1], rel_tol=.05)


def test_heat_of_the_dual_site_model_from_two_near_temperatures():
    T, h, Q = 296.0, .01, (26000.0, 16000.0)
    base = [(.65, 1.15), (2.77, .109)]
    for p in (.1, 1.0, 6.0):
        q = m.loading(base, p)
        at = [[(mk, b * math.exp(Qk / m.R * (1 / t - 1 / T))) for (mk, b), Qk in zip(base, Q)] for t in (T - h, T + h)]
        direct = m.isosteric(m.pressure_at(at[0], q), T - h, m.pressure_at(at[1], q), T + h)
        assert math.isclose(direct, m.two_site_heat(base, *Q, p), rel_tol=1e-5)


def test_data_files_are_the_size_that_was_read():
    assert len(m.pure_points("li100", "N2", 303)) == 40 and len(m.pure_points("li100", "O2", 303)) == 28
    assert len(m.pure_points("zeolite5a", "N2", 296)) == 9          # ten points, one misprint left out
    assert m.mixture_points("li100")[0] == (4.0, .818, 1.827, .08)


def test_least_work_of_an_impure_product():
    """RT sum y ln(y/f) against the Gibbs energy of product + rest - feed, for very much feed."""
    feed, prod = np.array([.2095, .0093, .7812]), np.array([.93, .04, .03])
    n, RT = 1e6, 2519.3
    rest = n * feed - prod
    g = lambda k: RT * np.sum(k * np.log(k / k.sum()))     # noqa: E731
    assert math.isclose(m.least_work(prod, feed, RT), g(prod) + g(rest) - g(n * feed), rel_tol=1e-4)
    assert math.isclose(m.least_work((1, 0, 0), feed, RT), RT * math.log(1 / .2095))


def test_loss_from_the_two_selectivities():
    hi, lo, r = (5.066, 1.359), (.8106, .2026), 1.359 / 5.066
    a, b = m.two_site(SN, SO, *hi), m.two_site(SN, SO, *lo)
    direct = (a[1] - b[1]) / ((a[0] - b[0]) * r)
    al = [q[0] / q[1] * p[1] / p[0] for q, p in ((a, hi), (b, lo))]
    kappa = (lo[1] / lo[0]) / r
    assert math.isclose(direct, (a[0] / al[0] - kappa * b[0] / al[1]) / (a[0] - b[0]))
    assert .25 < direct < .256 and al[1] > al[0]


def test_heat_released_is_the_sum_over_the_sites():
    base, Q = [(.648, 1.1466), (2.7727, .10897)], (26067., 16383.)
    p = [m.pressure_at(base, q) for q in (.5, 1.35)]
    closed = sum(mk * Qk * (b * p[1] / (1 + b * p[1]) - b * p[0] / (1 + b * p[0])) for (mk, b), Qk in zip(base, Q))
    q = np.linspace(.5, 1.35, 2001)
    f = np.array([m.two_site_heat(base, *Q, m.pressure_at(base, x)) for x in q])
    assert math.isclose(closed, float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(q))), rel_tol=1e-6)


def test_equal_oxygen_constants_are_a_weak_result():
    """Ratio of the two oxygen constants held at 2: the fit is hardly worse, alpha changes much."""
    n, o = m.pure_points("li100", "N2", 303), m.pure_points("li100", "O2", 303)
    one, two = m.fit_shared(n, o), m.fit_shared(n, o, ratio=2)
    assert math.isclose(two[1][0][1] / two[1][1][1], 2)
    al = [m.alpha(*m.two_site(g[0], g[1], 3.272, .728), .818) for g in (one, two)]
    assert two[2] / one[2] < 1.07 and al[1] - al[0] > .5
