"""Hand calculations and second routes for chapter 35."""
import itertools
import math
import random

from ch35 import buying as b


def test_reference_factor_from_moles():
    # second route: moles in one m3 from n = pV/RT, times the molar volume at 0 C, 1.01325 bar
    R = 8.314462618
    n = (0.90 - 0.01476) * 1e5 / (R * 313.15)
    assert math.isclose(b.reference_factor(0.90, 313.15, 0.01476), n * R * 273.15 / 101325, rel_tol=1e-12)
    assert b.reference_factor(b.P_REF, b.T_REF) == 1


def test_compression_bracket_by_integral():
    # integral of v dp along p v^g = 1, from p = 1 to 8, against g/(g-1) * bracket
    n, total = 200000, 0.0
    for i in range(n):
        p = 1 + 7 * (i + .5) / n
        total += p ** (-1 / 1.4) * 7 / n
    assert math.isclose(total, 1.4 / 0.4 * b.isentropic(8), rel_tol=1e-8)


def test_power_correction_undoes_itself():
    assert math.isclose(b.correct(b.correct(66, 1, 7, .9, 7.9), .9, 7.9, 1, 7), 66)


def test_mean_power_by_minutes():
    # 100 kW loaded, 28 kW idle, on 45 minutes of the hour
    assert math.isclose(b.mean_power(100, 80, 60), (45 * 100 + 15 * 28) / 60)


def test_annuity_by_a_bank_account():
    # the money in the account pays 1 a year and is empty after the last payment
    left = b.annuity(.08, 10)
    for _ in range(10):
        left = left * 1.08 - 1
    assert abs(left) < 1e-12


def test_present_cost_year_by_year():
    x = 58000 + sum((3000 + 60 * 8000 * .1) / 1.08 ** y for y in range(1, 11))
    assert math.isclose(b.present_cost(58000, 3000, 60, .1), x)


def test_sampling_by_listing_and_lottery():
    # every sample of 3 from a lot of 8 with 2 bad
    good = sum(1 for s in itertools.combinations(range(8), 3) if not {0, 1} & set(s))
    assert math.isclose(b.accept_lot(8, 2, 3), good / math.comb(8, 3))
    rnd = random.Random(3)
    hits = sum(min(rnd.sample(range(60), 19)) >= 6 for _ in range(40000)) / 40000
    assert abs(hits - b.accept_lot(60, 6, 19)) < .006


def test_binomial_against_nist_table():
    # NIST/SEMATECH handbook 6.2.3.2, plan (52, 3)
    for p, pa in ((.01, .998), (.05, .739), (.10, .223), (.12, .115)):
        assert abs(b.accept_binomial(52, p, 3) - pa) < 1.1e-3


def test_reach_against_matrix_powers():
    names = sorted({x for e in b.EDGES for x in e})
    n = len(names)
    g = [[int((x, y) in b.EDGES) for y in names] for x in names]
    power, total = g, [row[:] for row in g]
    for _ in range(n - 2):
        power = [[sum(power[i][k] * g[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        total = [[total[i][j] + power[i][j] for j in range(n)] for i in range(n)]
    for s in names:
        assert {names[j] for j in range(n) if total[names.index(s)][j]} == b.reach(b.EDGES, s)


def test_control_chart():
    assert abs(b.signal_probability(0) - .0027) < 1e-5          # NIST 6.3.2.1
    # waiting time by drawing
    rnd = random.Random(5)
    waits = []
    for _ in range(4000):
        k = 1
        while abs(rnd.gauss(2, 1)) <= 3:
            k += 1
        waits.append(k)
    assert abs(sum(waits) / 4000 - 1 / b.signal_probability(2)) < .3


def test_alarm_by_steps():
    # follow the sensor in small time steps
    tau, y, t, dt = 60 / math.log(10), 0.0, 0.0, 1e-3
    while y < 3:
        y += dt * (8 - y) / tau
        t += dt
    assert abs(5 + t - b.alarm_time(5, 60, 8, 3)) < .01


def test_normal_distribution_by_area():
    for x in (1, 1.645, 2, 3):
        n = 20000
        area = .5 + sum(math.exp(-((i + .5) * x / n) ** 2 / 2) for i in range(n)) * x / n / math.sqrt(2 * math.pi)
        assert abs(area - b.phi(x)) < 1e-8


def test_limits_from_twelve_readings():
    # two routes: Student's t by integration, and drawn baselines
    assert abs(b.false_alarm_estimated(12) - b.draw_baselines(12, 36, count=20000)[0]) < 6e-4
    # many readings: back to the known-mean value
    assert abs(b.false_alarm_estimated(300) - b.signal_probability(0)) < 4e-4
    # table value of t, 10 degrees of freedom, two-sided 5 %
    assert abs(b.student_tail(2.228, 10) - .05) < 1e-4


def test_specific_energy_season():
    # moles per m3 and work per m3 separately
    n1, n2 = 0.9e5 / (8.314462618 * 313.15), 0.9e5 / (8.314462618 * 283.15)
    assert math.isclose(b.energy_factor(.9, 7.9, 283.15) / b.energy_factor(.9, 7.9, 313.15), n1 / n2)


def test_line_swing_from_moles():
    moles = .1 * 40 / 3600 * 60 * 101325 / (8.314462618 * 273.15)
    assert math.isclose(b.line_swing(.1, 40, 60, 1, 313.15), moles * 8.314462618 * 313.15 / 1 / 1e5)
