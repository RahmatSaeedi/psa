"""Every check uses a hand value or a route that does not use the formula it tests."""
import math
import random

from ch23 import backup23 as B


def test_two_state_by_steps():
    """Follow the balance dA/dt = -lam A + r (1 - A) in small steps."""
    lam, r, a, dt = 6.1 / B.YEAR, 1 / 31.08, 1.0, 0.01
    for _ in range(int(72 / dt)):
        a += dt * (-lam * a + r * (1 - a))
    assert abs(a - B.transient(72, lam, r)) < 1e-5
    assert math.isclose(B.availability(1 / lam, 1 / r), r / (lam + r))


def test_availability_does_not_need_exponential_times():
    """Fixed repair time, uniform working time: the ratio of means still holds."""
    rng = random.Random(3)
    up = sum(rng.uniform(0, 200) for _ in range(200000))
    down = 200000 * 25
    assert abs(up / (up + down) - B.availability(100, 25)) < 0.002


def test_k_of_n_by_counting_states():
    a, n = 0.9, 4
    for k in range(1, n + 1):
        p = sum(math.prod(a if s >> i & 1 else 1 - a for i in range(n))
                for s in range(2**n) if bin(s).count("1") >= k)
        assert math.isclose(p, B.at_least(k, n, a))


def test_two_lines_by_steps():
    lam, r = 0.01, 0.1
    for beta, crews in ((0, 2), (0, 1), (.1, 2), (.1, 1)):
        p = [1.0, 0.0, 0.0]
        e = r if crews == 1 else 2 * r
        for _ in range(60000):
            f01, f02, f12 = 2 * (1 - beta) * lam * p[0], beta * lam * p[0], lam * p[1]
            f10, f21 = r * p[1], e * p[2]
            dt = 0.01
            p = [p[0] + dt * (f10 - f01 - f02), p[1] + dt * (f01 + f21 - f10 - f12), p[2] + dt * (f02 + f12 - f21)]
        assert all(abs(x - y) < 1e-6 for x, y in zip(p, B.two_lines(lam, r, beta, crews)))


def test_generator_by_drawing():
    rng, n = random.Random(5), 200000
    lost = total = 0.0
    p, m = 0.0165, 61.0
    for _ in range(n):
        t = rng.expovariate(1 / B.OUTAGE)
        total += t
        run = 0.0 if rng.random() < p else rng.expovariate(1 / m)
        lost += max(0.0, t - run)
    assert abs(lost / total - B.no_power(p, m)) < 0.003


def test_two_separate_failures_by_drawing():
    """Working and repair times of two lines drawn one after the other, 20000 years:
    hours and number of the times when both are down."""
    rng, end = random.Random(11), 20000 * B.YEAR
    rows = []
    for _ in range(2):
        t, r = 0.0, []
        while t < end:
            t += rng.expovariate((1 - B.BETA) / B.UP)
            d = rng.expovariate(1 / B.DOWN)
            r.append((t, t + d))
            t += d
        rows.append(r)
    x, y = rows
    i = j = n = 0
    total = 0.0
    while i < len(x) and j < len(y):
        a, b = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if a < b:
            total, n = total + b - a, n + 1
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    _, times, mean = B.stops()[0]
    assert abs(total / 20000 - times * mean) < 0.35
    assert abs(n / 20000 - times) < 0.015


def test_same_hours_as_the_design():
    parts = B.P.availability()["parts"]
    c = B.stops()
    mine = {"double": c[0], "planned": c[1], "power": c[-1]}
    for k, (_, f, t) in mine.items():
        assert math.isclose(f * t, parts[k] * B.YEAR, rel_tol=1e-9)
    assert math.isclose(sum(f * t for _, f, t in c[2:-1]), parts["common"] * B.YEAR, rel_tol=1e-9)
    assert math.isclose(1 - B.hours(c) / B.YEAR, B.P.availability()["plant"])


def test_blocks_give_the_line_of_the_design():
    f, h = B.line_hours()
    assert math.isclose(B.YEAR / f, B.UP) and math.isclose(h / f, B.DOWN)


def test_shortage_by_drawing():
    rng = random.Random(2)
    flows, s = B.day()
    n = 120000
    got = sum(max(0.0, rng.gauss(flows[i % 24], s) - 22.8) for i in range(n)) / n
    assert abs(got - B.shortage(22.8)[0]) < 0.03


def test_hand_values():
    assert math.isclose(B.cylinder(), 0.050 * (6569 - 580) * 0.022414, rel_tol=1e-3)
    one = [("x", 2.0, 10.0)]
    assert math.isclose(B.longer(10, one), 2 / math.e) and B.hours(one) == 20


def test_example_pair_by_hand():
    from ch23 import examples23 as E
    u, two, one = E.pair(1200, 36, 0.08)
    assert math.isclose(u, 3 / 103) and math.isclose(one, 0.08 * 3 / 103 * 8760)
    assert math.isclose(two, (0.92 * 3 / 103)**2 * 8760)


def test_changeover_by_drawing():
    """Hidden failures drawn one by one; the first stop or the next test finds each."""
    rng, years = random.Random(7), 2_000_000
    for calls, test in ((2.92, 1.0), (2.92, 1 / 12), (103.0, 1 / 12)):
        t, n = 0.0, 0
        while True:
            t += rng.expovariate(B.HIDDEN)
            if t > years:
                break
            stop, next_test = t + rng.expovariate(calls), (math.floor(t / test) + 1) * test
            n += stop < next_test
            t = min(stop, next_test)                 # repaired when it is found
        assert abs(n / years / B.gaps(calls, test) - 1) < 0.03


def test_changeover_limits():
    """Never more gaps than hidden failures; the short form for few calls."""
    assert B.gaps(1000, 1) < B.HIDDEN
    assert math.isclose(B.gaps(0.01, 0.1), 0.01 * B.HIDDEN * 0.1 / 2, rel_tol=1e-3)


def test_outbreak_failure_by_drawing():
    """First failure of either line: two separate rates and one common rate."""
    rng, n, lam = random.Random(9), 200000, 1 / B.UP
    hit = sum(min(rng.expovariate((1 - B.BETA) * lam), rng.expovariate((1 - B.BETA) * lam),
                  rng.expovariate(B.BETA * lam)) < B.OUTBREAK for _ in range(n))
    assert abs(hit / n - (1 - math.exp(-(2 - B.BETA) * lam * B.OUTBREAK))) < 0.004


def test_refill_uses_the_smaller_flow():
    assert math.isclose(B.refill(1), 720 / (35 - 24.98), rel_tol=1e-3) and math.isclose(B.refill(2), 48)


def test_calls_of_the_cylinders_agree_with_the_design():
    """The design counts them with its own function; by hand: no hour of the design day
    needs more than the tank, every hour needs more than the first tank had."""
    read = B.read
    flows = B.day()[0]
    assert max(flows) * B.RESTART < read("design", "oxygen_tank_gas")
    assert min(flows) * B.RESTART > read("design", "first_tank_gas")
    assert abs(B.calls(read("design", "oxygen_tank_gas")) - read("design", "reserve_calls")) < 0.06
    assert abs(B.calls(read("design", "first_tank_gas")) - read("design", "first_reserve_calls")) < 0.06
    assert math.isclose(60 * B.RESTART, read("design", "plant_restart_time"))
    assert math.isclose(B.P.GRID_OUT * B.YEAR / B.OUTAGE, read("design", "grid_cut_count"), rel_tol=1e-3)
