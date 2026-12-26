"""Hand calculations, published check values and second routes for chapter 5."""
import math

from bookdata import constant
from ch05 import thermo5 as t
from ch05.chapter5 import ENTROPY, entropy_air


def test_adiabat_by_small_steps():
    """Second route: dU = -P dV followed in many small steps, no power law."""
    n, V = 200000, 1.0
    T, stop = 300.0, 0.25
    dV = (stop - V) / n
    for _ in range(n):
        mid = T - 0.5 * t.R * T / V * dV / t.CV
        T, V = T - t.R * mid / (V + dV / 2) * dV / t.CV, V + dV
    assert math.isclose(T, 300 * 4**0.4, rel_tol=1e-6)
    ratio = 4**1.4
    assert math.isclose(T, t.hot(300, ratio), rel_tol=1e-6)


def test_shaft_work_is_the_integral_of_v_dp():
    T1, r, n = 308.15, 8.0, 20000
    P1 = 1e5
    v = lambda P: t.R * T1 / P1 * (P1 / P) ** (1 / 1.4)          # noqa: E731
    h = P1 * (r - 1) / n
    area = sum(v(P1 + (k + .5) * h) * h for k in range(n))
    assert math.isclose(area, t.stage_work(T1, r), rel_tol=1e-6)


def test_two_sevenths_by_hand():
    # 128^(2/7) = 4 exactly
    assert math.isclose(t.hot(300, 128), 1200, rel_tol=1e-12)


def test_real_heat_capacity_gives_nearly_the_same_temperature():
    """Second route: entropy of N2, O2, Ar from the JANAF tables (cp not constant)."""
    lo, hi = 300.0, 700.0
    goal = entropy_air(308.15) + t.R * math.log(8)
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if entropy_air(m) < goal else (lo, m)
    assert 3 < t.hot(308.15, 8) - lo < 6          # cp grows with T: slightly colder
    assert set(ENTROPY) == {"N2", "O2", "Ar"}


def test_best_intermediate_pressure_by_search():
    f = lambda p: t.stage_work(300, p) + t.stage_work(300, 8 / p)     # noqa: E731
    best = min((1 + 0.001 * k for k in range(1, 7000)), key=f)
    assert math.isclose(best, math.sqrt(8), abs_tol=0.001)


def test_many_stages_reach_the_isothermal_work():
    assert math.isclose(t.staged_work(300, 8, 20000), t.isothermal_work(300, 8), rel_tol=1e-4)


def test_vapour_pressure_against_the_published_check_values():
    # Wagner and Pruss 1993, Table 1
    assert math.isclose(t.psat_ref(273.16), 611.657, rel_tol=1e-6)
    assert math.isclose(t.psat_ref(373.1243), 101325, rel_tol=1e-6)
    assert math.isclose(t.latent_ref(273.16), 2500.5e3 * t.MW / 1000, rel_tol=1e-3)
    assert math.isclose(t.latent_ref(373.1243), (2675.7 - 419.05) * t.MW, rel_tol=1e-3)


def test_magnus_against_reference():
    for c in range(1, 51):
        assert abs(t.psat(c) / t.psat_ref(c + 273.15) - 1) < 0.004
        assert abs(t.magnus_latent(c + 273.15) / t.latent_ref(c + 273.15) - 1) < 0.012
    assert math.isclose(t.dew_point(t.psat(17.0)), 17.0, abs_tol=1e-9)


def test_machine_against_a_whole_machine_balance():
    """Second route for the heat: power + latent heat, from inlet and outlet only."""
    P, Q, drops, w = t.machine(1e5, 8e5, 35, .65, 10, .75)
    w1 = t.humidity_ratio(.65 * t.psat(35), 1e5)
    assert math.isclose(sum(drops), 10 * (w1 - w), rel_tol=1e-12)
    assert math.isclose(Q, P + 10 * (w1 - w) * t.latent_ref(308.15), rel_tol=1e-12)
    # one stage or two, the water left in the air is the same
    assert math.isclose(t.machine(1e5, 8e5, 35, .65, 10, .75, stages=1)[3], w, rel_tol=1e-12)
    # vapour with its own heat capacity changes the power by less than 1 %
    other = t.machine(1e5, 8e5, 35, .65, 10, .75, cp_water=constant("cp_water_vapour_298"))[0]
    assert abs(other / P - 1) < 0.01


def test_data_sheet_efficiency():
    """The printed 81.06 % follows from the printed flow, pressure and power."""
    V = constant("cagi_cpi75_flow") * 0.3048**3 / 60
    psi = 6894.757
    r = (constant("cagi_cpi75_pressure") + 14.5) / 14.5
    ideal = 14.5 * psi * V * 3.5 * (r**(2 / 7) - 1)
    assert abs(ideal / (1000 * constant("cagi_cpi75_power")) - constant("cagi_cpi75_efficiency")) < 5e-4


def test_air_pressure_by_small_steps():
    P, h, dz = 101325.0, 0.0, 0.5
    while h < 1790:
        T = 288.15 - 0.0065 * (h + dz / 2)
        P *= math.exp(-0.0289644 * 9.80665 * dz / (t.R * T))
        h += dz
    assert math.isclose(P, t.air_pressure(1790), rel_tol=1e-6)


def test_frost_point_is_the_root_and_lies_above_the_dew_point():
    p = t.psat(3) / 8
    assert math.isclose(t.psat_ice(t.frost_point(p)), p, rel_tol=1e-12)
    assert t.dew_point(p) < t.frost_point(p) < 0
    # ice and liquid meet at the triple point: 611.657 Pa (Wagner and Pruss 1993)
    assert math.isclose(t.psat_ice(0.01), 611.657, rel_tol=2e-3)


def test_boiling_point_by_two_routes():
    T = t.boiling_point(t.air_pressure(1790))
    assert math.isclose(t.psat_ref(T), t.air_pressure(1790), rel_tol=5e-3)


def test_doubling_interval_against_the_reference_equation():
    for c, tol in ((5, .06), (25, .06), (40, .06)):
        T, d = c + 273.15, t.doubling(c + 273.15)
        assert abs(t.psat_ref(T + d / 2) / t.psat_ref(T - d / 2) / 2 - 1) < tol


def test_enhancement_fits_agree_near_one_bar_only():
    near, far = t.enhancement(25, 1e5), t.enhancement(35, 8e5)
    assert max(near) - min(near) < 2e-3
    assert 1.02 < min(far) < max(far) < 1.04


def test_closed_formula_of_the_humid_machine():
    """eq-ch05-humid-power against the stage-by-stage program."""
    P, _, drops, _ = t.machine(1e5, 8e5, 35, .65, 10, .75)
    w1 = t.humidity_ratio(.65 * t.psat(35), 1e5)
    wi = t.humidity_ratio(t.psat(35), 1e5 * 8**.5)
    hand = 10 * (2 + w1 + wi) * t.CP * 308.15 / .75 * (8**(1 / 7) - 1)
    assert math.isclose(P, hand, rel_tol=1e-12)
    assert math.isclose(drops[0], 10 * (w1 - wi), rel_tol=1e-12)


def test_sensitivity_ratios():
    base = t.stage_work(308.15, 8)
    assert math.isclose(t.stage_work(308.15, 8 / .97) / base, 1.0195, abs_tol=1e-4)
    assert math.isclose(t.stage_work(318.15, 8) / base, 318.15 / 308.15, rel_tol=1e-12)
