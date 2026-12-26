import math

from ch01 import hospital as h


def test_alveolar_by_hand():
    # (760 - 47) * 0.209476 - 40 / 0.8 = 99.36 mmHg
    assert math.isclose(h.alveolar(h.air_pressure(0)) / h.MMHG, 99.36, abs_tol=0.02)


def test_exact_equation_from_a_nitrogen_balance():
    # litres of dry gas per minute: choose alveolar CO2 share, solve all three balances
    total, f = 101.325, 0.35
    dry = total - h.P_WATER
    fc = h.P_CO2 / dry
    leave = 5.0
    enter = None
    co2 = fc * leave
    used = co2 / h.RQ
    enter = leave - co2 + used
    fo = (enter * f - used) / leave
    assert math.isclose((1 - f) * enter, (1 - fo - fc) * leave)
    assert math.isclose(fo * dry, h.alveolar_exact(total, f))


def test_kabul_pressure_agrees_with_chapter_9():
    assert math.isclose(h.air_pressure(1790) / 101.325, 0.805, abs_tol=0.001)


def test_half_saturation():
    assert math.isclose(h.saturation(h.P50), 0.5)
    assert math.isclose(h.saturation(100 * h.MMHG), 1 / (1 + (26.8 / 100) ** 2.7))


def test_mixing_by_counting():
    # one minute: 5 L of 93 % and 25 L of air
    assert math.isclose(h.inspired(5, .93, 30), (4.65 + 25 * h.Y_AIR) / 30)
    assert h.inspired(40, .93, 30) == .93


def test_mixing_lies_in_the_published_ranges():
    # WHO 2023, Fig. 1.9: mask 5-10 L/min 0.30-0.50; cannula 1-5 L/min 0.23-0.35
    assert .30 < h.inspired(5, .93, 30) and h.inspired(10, .93, 30) < .50
    assert .23 <= h.inspired(1, .93, 30) + .005 and h.inspired(5, .93, 30) < .35


def test_purity_and_flow_against_the_balance_of_chapter_4():
    from ch04.argon import purity
    n = 400 * (.93 / h.Y_AIR - 1)
    for v in (430, 480, 600):
        y = h.Y_AIR * (1 + n / v)
        air = v * y / h.Y_AIR
        assert math.isclose(purity(h.Y_AIR, h.Y_AR, h.Y_N2, n / (air * h.Y_N2)), y, rel_tol=2e-3)   # 0.03 % trace gases


def test_two_tests_give_the_two_constants():
    p1, p2 = h.ward_pressure(100, 0), h.ward_pressure(100, 100)
    k1 = (p1 - p2) / (200 ** 2 - 100 ** 2)
    k2 = (h.SUPPLY - p1) / 100 ** 2 - k1
    assert math.isclose(k1, h.K1) and math.isclose(k2, h.K2)


def test_limit_by_search():
    for other in (0, 60, 110):
        v = h._bisect(lambda x: h.ward_pressure(x, other) - h.NEED, 0, 400)
        assert math.isclose(v, h.ward_limit(other), rel_tol=1e-9)


def test_expanding_gas_refitted_to_the_same_tests():
    k1, k2 = h.refit_exact()
    assert math.isclose(h.ward_pressure_exact(100, 0, k1, k2), 3.95, abs_tol=1e-9)
    assert math.isclose(h.ward_pressure_exact(100, 100, k1, k2), 3.65, abs_tol=1e-9)
    v = h._bisect(lambda x: h.ward_pressure_exact(x, h.OTHER, k1, k2) - h.NEED, 0, 200)
    assert abs(v / h.ward_limit(h.OTHER) - 1) < .01
    # extrapolation: the pressure of the night does move
    assert .05 < h.ward_pressure(160, 110) - h.ward_pressure_exact(160, 110, k1, k2) < .12


def test_expanding_gas_by_small_steps():
    # walk along both pipes with the local density, no closed formula
    k1, k2 = h.refit_exact()
    ps = p = h.SUPPLY + h.ATM
    for k, v in ((k1, 270), (k2, 160)):
        for _ in range(20000):
            p -= k * v * v * ps / p / 20000
    assert math.isclose(p - h.ATM, h.ward_pressure_exact(160, 110, k1, k2), abs_tol=1e-4)


def test_falling_friction_keeps_eight_patients():
    assert math.isclose(h.ward_pressure_friction(100, 0), 3.95) and math.isclose(h.ward_pressure_friction(100, 100), 3.65)
    v = h._bisect(lambda x: h.ward_pressure_friction(x, h.OTHER) - h.NEED, 1, 200)
    assert int(v / 10) == int(h.ward_limit(h.OTHER) / 10) == 8
    re, f = h.tube_friction(200)
    x = 1 / math.sqrt(f)
    assert math.isclose(x, -2 * math.log10(1.5e-6 / .012 / 3.7 + 2.51 * x / re), rel_tol=1e-9)


def test_kabul_by_partial_pressures():
    # count litres at the reference pressure: 7.94 of 93 % and the rest room air, in 24.16
    sea, kab = h.air_pressure(0), h.air_pressure(1790)
    total = 30 * kab / sea
    fraction = (7.94 * .93 + (total - 7.94) * h.Y_AIR) / total
    assert math.isclose(fraction * (kab - h.P_WATER), h.inspired(6, .93, 30) * (sea - h.P_WATER), rel_tol=1e-3)


def test_pipe_constant_against_a_pressure_loss_in_si():
    # 280 L/min through 12 mm: loss = f L/D rho u^2/2 with the velocity at line pressure
    rho = 0.032 * (4.2 + h.ATM) * 1e5 / (8.314462618 * 293.15)
    u = 280 / 60000 * h.ATM / (4.2 + h.ATM) / (math.pi * .012 ** 2 / 4)
    loss = .03 * 150 / .012 * rho * u ** 2 / 2 / 1e5
    assert math.isclose(loss, h.pipe_constant(150, .012) * 280 ** 2, rel_tol=1e-6)


def test_reserve_by_steps():
    # empty the tank second by second
    p, minutes, step = 7.0, 0.0, 1 / 60
    while p > 4.7:
        p -= 280 * step * h.ATM / 3000
        minutes += step
    assert abs(minutes - h.reserve(3000, 7.0, 4.7, 280)) < 0.03
