"""Hand calculations and second routes. A test never writes a file the book prints."""
import math
import random

import numpy as np
from ch12 import bed_cells as cells
from ch12 import bed_waves as b


def test_isotherm_by_hand():
    # 1.0023 x 5 = 5.0117; b_O x 1.4033 = 0.1246; sum with 1: 6.1363
    qn, qo = b.loadings(b.Y_F)
    assert math.isclose(qn, 2.29 * 5.0117 / 6.1363, rel_tol=1e-3)
    assert math.isclose(qo, 2.29 * 0.1246 / 6.1363, rel_tol=1e-2)


def test_slope_against_difference():
    h = 1e-6
    for y in (0.1, 0.5):
        num = (b.loadings(y + h)[0] - b.loadings(y - h)[0]) / (2 * h * b.total_c())
        assert math.isclose(b.slope(y), num, rel_tol=1e-6)


def test_wave_speed_by_following_molecules():
    """A molecule moves with the gas while it is in the gas and rests while adsorbed."""
    rng, ratio, v = random.Random(3), 9.0, 0.5         # rho_b (dq/dc) / eps = 9
    total = 0.0
    for _ in range(400):
        gas = sum(rng.expovariate(1.0) for _ in range(300))
        held = sum(rng.expovariate(1.0 / ratio) for _ in range(300))
        total += v * gas / (gas + held)
    eps = 0.39
    assert math.isclose(total / 400, b.wave(v * eps, ratio * eps / b.RHO), rel_tol=0.02)


def test_shock_is_the_whole_bed_balance():
    f = b.Front()
    held = b.EPS * f.c * f.y_f + b.RHO * f.qn
    assert math.isclose(f.t_st, held * f.length / (f.u * f.c * f.y_f), rel_tol=1e-12)


def test_langmuir_chord_is_geometric_mean():
    f = b.Front()
    assert math.isclose(f.qn / f.c / f.y_f, math.sqrt(b.slope(0) * b.slope(b.Y_F)), rel_tol=1e-9)
    assert math.isclose(b.slope(0) / (f.qn / f.c / f.y_f), 1 / f.r, rel_tol=1e-9)


def test_front_solves_the_rate_equation():
    """Integrate dtheta/dt = k (theta* - theta) step by step from 1 % to 99 %."""
    k, r = 0.9, 0.25
    th, t, dt = 0.01, 0.0, 1e-4
    while th < 0.99:
        def rate(x):
            return k * (x / (r + (1 - r) * x) - x)
        m = th + dt / 2 * rate(th)
        th, t = th + dt * rate(m), t + dt
    assert math.isclose(t, b.front_time(0.99, k, r) - b.front_time(0.01, k, r), abs_tol=2e-3)


def test_front_is_centred_on_t_st():
    th = np.linspace(0, 1, 200001)[1:-1]
    r = 0.14
    t = (r * np.log(th) - np.log(1 - th)) / (1 - r) - 1
    assert abs(np.trapezoid(t, th)) < 1e-3


def test_hall_model_of_the_literature():
    """Zarcheva and Chu 2025, eq. 15: N(T - 1) = [-ln((1 - X)/X^r)]/(1 - r) - 1."""
    for x in (.05, .5, .9):
        assert math.isclose(b.front_time(x, 1, .3), -math.log((1 - x) / x**.3) / .7 - 1, rel_tol=1e-12)


def test_inverse():
    for x in (1e-6, .3, .999):
        assert math.isclose(b.front_theta(b.front_time(x, .9, .14), .9, .14), x, rel_tol=1e-6)


def test_two_component_equilibrium_is_linear():
    """q_O falls in a straight line with q_N at constant pressure (derivation, bulk front)."""
    f = b.Front()
    for y in (.1, .4, .7):
        n, o = b.loadings(y)
        assert math.isclose((f.qo0 - o) / (f.qo0 - f.qo), n / f.qn, rel_tol=1e-9)


def test_numerical_bed_finds_front():
    f = b.Front(length=0.6)
    for bulk, r in ((False, f.r), (True, f.r * f.s)):
        s = cells.run(f, bulk=bulk, cells=240)
        assert abs(s.closure) < 1e-9
        th = 0.01 / b.Y_F if not bulk else b.to_solid(0.01 / b.Y_F, f.s)
        assert abs(s.time_of(0.01) - f.t_st - b.front_time(th, f.k, r)) < 0.08
        if bulk:
            assert math.isclose(s.u_early, f.u_p, rel_tol=2e-3)


def test_outlet_velocity_by_oxygen_count():
    """O2 out = O2 fed + O2 pushed out of voids and zeolite, per second."""
    f = b.Front()
    out = f.u * f.c * (1 - f.y_f) + f.w * (b.EPS * f.c * f.y_f + b.RHO * (f.qo0 - f.qo))
    assert math.isclose(f.u_p * f.c, out, rel_tol=1e-9)


def test_ldf_rate_by_hand():
    """Relation of chapter 11: D_e 3.06e-7 m2/s, Lambda 0.33 + 1035 x 1.870/205.8, k_f 0.0418 m/s."""
    lam = 0.33 + 1035 * 1.870 / 205.8
    lag = lam * 0.0016**2 / (60 * 3.059e-7) + lam * 0.0016 / (6 * 0.0418)
    assert math.isclose(b.ldf_rate()[0], 1 / lag, rel_tol=5e-3)
    assert abs(b.K - b.ldf_rate()[0]) < 0.01


def test_mean_of_collected_gas():
    """The integral of xi in closed form against a sum over the curve."""
    f = b.Front()
    t = np.linspace(20.0, 30.0, 4001)
    xi = [b.front_theta(x - f.t_st, f.k, f.r * f.s) for x in t]
    assert math.isclose(np.trapezoid(xi, t), b.mean_by_hand(f, 30.0)[1], rel_tol=1e-3)


def test_heat_shortens_breakthrough():
    from ch12 import bed_heat
    hot, cold = bed_heat.run(cells=60, t_end=30), bed_heat.run(cells=60, t_end=30, heat=0.0)
    assert abs(hot["closure"]) < 1e-6 and abs(cold["closure"]) < 1e-6
    assert abs(cold["t_b"] - b.Front().t_break()) < 0.3
    assert 3.0 < cold["t_b"] - hot["t_b"] < 5.0
    assert abs(hot["rise"] - bed_heat.hand_rise()[0]) < 2.0
