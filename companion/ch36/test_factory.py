"""Second routes for chapter 36: numerical integrals, direct geometry, random trials."""
import math
import random

from ch36 import factory as F


def test_leak_by_hand_and_by_the_missing_pressure():
    s1, s2 = (7.0, .920, 12.0), (7.0, .914, 24.0)
    lost, dp, rate = F.leak(s1, s2, 2.4, 12)
    # other route: the pressure a tight skid would have, and the gas that is missing at T2
    missing = 7.92 * 297.15 / 285.15 - 7.914
    assert math.isclose(missing * 1e5 * 2.4 / (8.314462618 * 297.15) * 22.41396954 / 12, rate, rel_tol=1e-6)
    # the pressure of the warm gas brought back to the first temperature (UFC 4-390-01)
    assert math.isclose(7.92 - 7.914 * 285.15 / 297.15, dp, rel_tol=1e-9)
    assert abs(F.leak(s1, (7.92 * 297.15 / 285.15 - .914, .914, 24.0), 2.4, 12)[2]) < 1e-9


def test_uncertainty_by_random_readings():
    rng, p, t = random.Random(3), 7.92, 290.0
    x = [1 - (p + rng.gauss(0, .005)) * (t + rng.gauss(0, .5))
         / ((p + rng.gauss(0, .005)) * (t + rng.gauss(0, .5))) for _ in range(40000)]
    m = sum(x) / len(x)
    s = math.sqrt(sum((v - m) ** 2 for v in x) / len(x))
    assert math.isclose(s, F.share_uncertainty(p, t, .005, .5), rel_tol=.03)


def test_gas_energy_is_the_area_under_p_v():
    p1, v1, pa = (14.3 + F.PATM) * 1e5, 1.9, F.PATM * 1e5
    v2, n = v1 * (p1 / pa) ** (1 / F.GAMMA), 200000
    h = (v2 - v1) / n
    area = sum(p1 * (v1 / (v1 + (k + .5) * h)) ** F.GAMMA * h for k in range(n))
    assert math.isclose(area, F.gas_energy(14.3, 1.9), rel_tol=1e-6)


def test_shell_volume_from_the_new_radius_and_length():
    D, t, E, nu, p = 1000.0, 8.0, 210000.0, .3, 1.43
    sh, sl = p * D / (2 * t), p * D / (4 * t)
    r2, l2 = 1 + (sh - nu * sl) / E, 1 + (sl - nu * sh) / E
    assert math.isclose(1.9 * (r2 * r2 * l2 - 1), F.water_added(p * 1e6, 1.9, 1, D, t, E, nu)[1], rel_tol=2e-3)


def test_oval_ring_by_least_energy():
    """The final amplitude is searched for on a drawn ring; no formula for the moment."""
    r, t, E, nu, p, w0 = 500.0, 8.0, 210000.0, .3, 1.0, 1.25
    stiff, n = E * t**3 / 12 / (1 - nu**2), 2000

    def ring(a):
        base = r
        for _ in range(3):                                  # same perimeter as the circle
            xy = [((base + a * math.cos(2 * q)) * math.cos(q), (base + a * math.cos(2 * q)) * math.sin(q))
                  for q in (2 * math.pi * k / n for k in range(n))]
            per = sum(math.dist(xy[k - 1], xy[k]) for k in range(n))
            base *= 2 * math.pi * r * math.sin(math.pi / n) / (math.pi / n) / per
        area = sum(xy[k - 1][0] * xy[k][1] - xy[k][0] * xy[k - 1][1] for k in range(n)) / 2
        turn = []
        for k in range(n):
            a1 = math.atan2(xy[k - 1][1] - xy[k - 2][1], xy[k - 1][0] - xy[k - 2][0])
            a2 = math.atan2(xy[k][1] - xy[k - 1][1], xy[k][0] - xy[k - 1][0])
            turn.append(((a2 - a1 + math.pi) % (2 * math.pi) - math.pi)
                        * 2 / (math.dist(xy[k - 1], xy[k]) + math.dist(xy[k - 2], xy[k - 1])))
        return area, turn

    start = ring(w0)[1]

    def energy(a):
        area, turn = ring(a)
        return stiff / 2 * sum((x - y) ** 2 for x, y in zip(turn, start)) * 2 * math.pi * r / n - p * area

    h = .3                                                  # vertex of the parabola through 3 points
    e0, e1, e2 = energy(0.0), energy(h), energy(2 * h)
    best = h * (3 * e0 - 4 * e1 + e2) / (2 * (e0 - 2 * e1 + e2))
    assert math.isclose(best, w0 / (1 + F.rounding(p, 2 * r, t, E, nu)), rel_tol=.02)


def test_published_oval_pipe():
    assert abs(6 * 90.4 * 1.1 / 4.16 / (1 + F.rounding(3.5, 214.94, 4.16, 210000, .3)) - 70.11) < .05


def test_sampling_by_counting_and_by_trials():
    assert math.isclose(F.miss_all(40, 4, 4), math.comb(36, 4) / math.comb(40, 4))
    rng = random.Random(5)
    hits = sum(min(rng.sample(range(40), 12)) >= 4 for _ in range(40000)) / 40000
    assert abs(hits - F.miss_all(40, 4, 12)) < .01
    assert F.miss_all(40, 4, 21) <= .05 < F.miss_all(40, 4, 20)
    assert abs(F.upper_share(60) - 3 / 60) < .002


def test_inspection_pays_only_above_the_break_even():
    p = 1 / (.9 * 195)
    assert math.isclose(F.cost(p, 5, 200), F.cost(p, 5, 200, 1, .9))
    rng, total = random.Random(8), 0
    for _ in range(200000):
        total += 1 + (rng.random() < .02) * (5 if rng.random() < .9 else 200)
    assert abs(total / 200000 - F.cost(.02, 5, 200, 1, .9)) < .08


def test_stress_by_the_sum_of_small_forces():
    p, D, t, n = 1.43, 1000.0, 8.0, 10000
    up = sum(p * (D / 2) * (math.pi / n) * math.sin(math.pi * (k + .5) / n) for k in range(n))
    assert math.isclose(up / (2 * t), F.hoop(14.3, D, t), rel_tol=1e-6)


def test_flaw_and_life_ratio():
    """Paris law with exponent 3, crack followed in small steps."""
    def cycles(r):
        a, n, da = 1 / r**2, 0.0, 1e-5
        while a < 1:
            n += da / (a + da / 2) ** 1.5
            a += da
        return n
    assert math.isclose(cycles(1.43) / cycles(1.25), .43 / .25, rel_tol=1e-3)


def test_moment_of_an_oval_ring_by_adding_small_forces():
    """Pressure on a quarter of a drawn ring, moments about the end of the short axis: P r w at each end."""
    p, r, w, n = 1.0, 500.0, .24, 20000
    pts = [((r + w * math.cos(2 * q)) * math.cos(q), (r + w * math.cos(2 * q)) * math.sin(q))
           for q in (math.pi / 2 * k / n for k in range(n + 1))]
    top, side = pts[-1], pts[0]
    turn = p * side[0] * (side[0] - top[0])                 # hoop force at the end of the long axis
    for (x1, y1), (x2, y2) in zip(pts, pts[1:]):            # outward force on a small piece
        fx, fy = p * (y2 - y1), -p * (x2 - x1)
        turn -= ((x1 + x2) / 2 - top[0]) * fy - ((y1 + y2) / 2 - top[1]) * fx
    assert math.isclose(turn / 2, p * r * w, rel_tol=1e-3)


def test_trapped_air_and_work_on_the_outside_air():
    v = 5.0 - F.air_volume(14.3, 5.0)                       # litres left when compressed
    assert math.isclose((14.3 + F.PATM) * v, F.PATM * 5.0)
    push, v2 = F.air_push(14.3, 1.9)
    p1, h, n = 14.3 + F.PATM, (v2 - 1.9) / 200000, 200000   # area above the outside pressure
    net = sum((p1 * (1.9 / (1.9 + (k + .5) * h)) ** F.GAMMA - F.PATM) * 1e5 * h for k in range(n))
    assert math.isclose(net, F.gas_energy(14.3, 1.9) - push, rel_tol=1e-6)


def test_accepting_time_meets_the_rule_exactly():
    us, n1 = F.share_uncertainty(7.92, 290, .005, .5), 801.7
    t = F.accept_hours(15, 3.1, n1, us)
    assert math.isclose(3.1 + F.detectable_rate(t, n1, us), 15)
    assert math.isclose(F.accept_hours(15, 0, n1, us), F.test_hours(15, n1, us))


def test_sampling_with_imperfect_detection_by_trials():
    assert math.isclose(F.miss_all_pod(40, 4, 12, 1.0), F.miss_all(40, 4, 12))
    rng, m = random.Random(9), 40000
    miss = sum(all(i >= 4 or rng.random() > .7 for i in rng.sample(range(40), 20)) for _ in range(m)) / m
    assert abs(miss - F.miss_all_pod(40, 4, 20, .7)) < .01
    assert F.miss_all_pod(40, 4, 30, .7) <= .05 < F.miss_all_pod(40, 4, 29, .7)
