"""Chapter 30: the formulas against hand calculations and second routes."""
import itertools
import math

import pytest

from ch30 import ch30_pipeline as p

P1 = p.P_SET + p.PATM
Q = p.section_flows()


def test_mixture_and_density():
    assert p.M == pytest.approx(0.0322, abs=5e-5)
    assert p.RHO_B == pytest.approx(101325 * p.M / (8.314462618 * 293.15))


def test_level_by_drawing_patients():
    """Mean + 2.326 s is passed about 1 % of the time when beds are drawn at random."""
    import random
    rnd = random.Random(3)
    areas = [a for a in p.demand.AREAS if a.name in p.WARDS]
    limit, n, over = p.level(p.WARDS)[1], 20000, 0
    for _ in range(n):
        flow = sum(a.flow * sum(rnd.random() < p.demand.probability(a, True)
                                for _ in range(a.beds)) for a in areas)
        over += flow > limit
    assert 0.004 < over / n < 0.025


def test_main_is_smaller_than_the_sum_of_the_branches():
    parts = [p.level([a.name])[1] for a in p.demand.AREAS
             if a.name not in ("intensive care", "high dependency")]
    assert Q["M1"] < p.ICU + p.HDU + p.THEATRE + sum(parts)
    for (a, _), (b, _) in itertools.pairwise(p.PATH):
        assert Q[a] > Q[b]


def test_drop_by_hand():
    """Written out with volumes instead of mass flux."""
    q = 976.6 / 60000
    d = 0.0396
    f = p.friction(4 * p.RHO_B * q / (math.pi * d * p.MU), p.ROUGH / d)
    hand = 8 * f * 156 * p.RHO_B * p.PB * q**2 / (math.pi**2 * d**5 * P1)
    assert p.drop(P1, 120, d, 976.6) == pytest.approx(hand, rel=1e-9)


def test_squares_against_small_steps():
    """The gas expands on the way: 20000 short pieces, each with its own density."""
    x, n = P1, 20000
    for _ in range(n):
        x -= p.drop(x, 120 / n, .0202, 976.6)
    assert math.sqrt(P1**2 - p.squares(120, .0202, 976.6)) == pytest.approx(x, rel=1e-5)


def test_bore_needed_is_the_inverse_of_drop():
    d = p.bore_needed(P1, 60, 500)
    assert p.drop(P1, 1, d, 500) == pytest.approx(60, rel=1e-6)


def test_ring_closes_and_balances():
    sec = [(60, .0262), (80, .0262), (100, .0202)]
    q = p.ring(sec, [200, 300])
    assert q[0] - q[1] == pytest.approx(200) and q[1] - q[2] == pytest.approx(300)
    a = sum(p.squares(l, d, x) for (l, d), x in zip(sec, q))
    assert abs(a) < 1e-6 * p.squares(60, .0262, q[0])
    # second route: Hardy Cross corrections from a bad first guess
    x = [500, 300, 0]
    for _ in range(60):
        top = sum(p.squares(l, d, v) for (l, d), v in zip(sec, x))
        slope = sum((p.squares(l, d, v + .01) - p.squares(l, d, v - .01)) / .02
                    for (l, d), v in zip(sec, x))
        x = [v - top / slope for v in x]
    assert x[0] == pytest.approx(q[0], abs=.05)


def test_cut_ring_is_a_plain_line():
    sec = [(60, .0262), (80, .0262), (100, .0262)]
    q = p.ring(sec, [200, 300], cut=2)
    assert q == [500, 300, 0]
    got = p.ring_pressures(4.1e5, sec, q, cut=2)[1]
    a = (4.1e5 + p.PATM)**2 - p.squares(60, .0262, 500) - p.squares(80, .0262, 300)
    assert got == pytest.approx(math.sqrt(a) - p.PATM)
    other = p.ring_pressures(4.1e5, sec, p.ring(sec, [200, 300], cut=0), cut=0)[0]
    b = (4.1e5 + p.PATM)**2 - p.squares(100, .0262, 500) - p.squares(80, .0262, 200)
    assert other == pytest.approx(math.sqrt(b) - p.PATM)


def test_steps_of_the_sources():
    """Walk down from the first set point: every source must feed the bed alone."""
    loss, droop, valve, gap = .1e5, .1e5, .05e5, .1e5
    s = p.lowest_first_set(3, loss, droop, valve, gap)
    for _ in range(2):
        s -= droop + gap
    assert s - droop - valve - loss == pytest.approx(p.P_MIN)


def test_fall_time_by_mole_balance():
    v, t = 0.1, p.fall_time(0.1, 4e5, 3.7e5, 200)
    moles = v * .3e5 / (8.314462618 * 293.15)
    assert t == pytest.approx(moles / (p.PB * 200 / 60000 / (8.314462618 * 293.15)))


def test_leak_and_temperature():
    pa = 1.09e6
    assert p.leak(.4, pa, 293.15, pa * 290 / 293.15, 290, 7200) == pytest.approx(0, abs=1e-9)
    # published example: 14 bar gauge, 13 to 17 C -> 14.21 bar gauge
    assert 15.013 * 290.15 / 286.15 - 1.013 == pytest.approx(14.21, abs=.005)


def test_sweeps_by_small_steps():
    y, n, h = 0.0, 0.0, 1e-4
    while y < .90:
        y += (.93 - y) * h
        n += h
    assert n == pytest.approx(p.sweeps(0, .93, .90), abs=1e-3)


def test_optimum_diameter_rule():
    """Least sum of L D at fixed loss: no small change of two diameters does better."""
    ls, qs = [120, 45, 60], [977, 837, 700]
    best = [q**(1 / 3) for q in qs]
    loss = sum(l * q * q / d**5 for l, q, d in zip(ls, qs, best))
    cost = sum(l * d for l, d in zip(ls, best))
    for e in (-.02, .02):
        d = [best[0] * (1 + e), best[1], None]
        rest = loss - sum(l * q * q / x**5 for l, q, x in zip(ls, qs, d) if x)
        d[2] = (ls[2] * qs[2]**2 / rest)**.2
        assert sum(l * x for l, x in zip(ls, d)) > cost


def test_colebrook_is_satisfied():
    re, eps = 6.8e4, p.ROUGH / .0202
    f = p.friction(re, eps)
    assert 1 / math.sqrt(f) == pytest.approx(
        -2 * math.log10(eps / 3.7 + 2.51 / (re * math.sqrt(f))), rel=1e-6)


def test_set_pressure_and_interface_pressure():
    """With 4.2 bar as set pressure the bed loses droop and valve loss as well."""
    from ch30 import ch30_numbers as n
    high, low = n.bed_from(4.2e5), n.bed_from(4.05e5)
    assert min(high) == pytest.approx(4.1196e5, abs=20)
    for a, b in zip(high, low):            # thinner gas: slightly more than 0.15 bar
        assert .150e5 < a - b < .154e5


def test_tank_gas_of_the_text():
    """The hand formula of the tank (moles at both pressures) against the design values."""
    from bookdata import read
    v = read("design", "oxygen_tank_volume")
    high = read("design", "oxygen_tank_start")
    low = read("design", "oxygen_tank_pressure_needed")
    moles = v * (high - low) * 1e5 / (8.314462618 * 315)
    assert moles * 0.0224140 == pytest.approx(read("design", "oxygen_tank_gas"), rel=.005)
    out = read("design", "plant_event_tank_gas") / 0.0224140 * 8.314462618 * 315 / v / 1e5
    assert high - out == pytest.approx(read("design", "oxygen_tank_event_pressure"), abs=.01)
