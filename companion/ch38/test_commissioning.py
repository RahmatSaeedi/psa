"""Second routes for chapter 38: random trials, small steps, counting of moles."""
import math
import random

from ch38 import commissioning as C
from ch38 import startup38


def spread(xs):
    m = sum(xs) / len(xs)
    return m, math.sqrt(sum((x - m)**2 for x in xs) / len(xs))


def test_alarm_time_by_small_steps():
    y, t, dt = 93.4, 6.0, 1e-3
    while y > 90:
        y += (85 - y) / 8 * dt
        t += dt
    assert math.isclose(t, C.alarm_delay(6, 8, 93.4, 85, 90), abs_tol=5e-3)


def test_reserve_and_dip_by_emptying_a_vessel():
    n = 7e5 * 3 / (C.R * 298.15)
    out = 30 * 101325 / (C.R * 273.15) / 3600          # mol/s
    t = 0
    while n * C.R * 298.15 / 3 > 4.5e5:
        n -= out
        t += 1
    assert abs(t / 60 - C.reserve_minutes(3, 7, 4.5, 30, 25)) < 0.03
    dip = 4 * out * C.R * 298.15 / 0.8 / 1e5
    assert math.isclose(dip, C.pressure_dip(0.8, 30, 4, 25), rel_tol=1e-9)


def test_reserve_without_heat_by_small_withdrawals():
    # first law of the open tank: d(n cv T) = cp T dn, small steps
    n = n0 = 7e5 * 3 / (C.R * 298.15)
    T, dn = 298.15, n0 * 1e-5
    while n * C.R * T / 3 > 4.5e5:
        T -= (1.4 - 1) * T * dn / n
        n -= dn
    left = n0 - n                                  # moles delivered
    slow = 2.5e5 * 3 / (C.R * 298.15)              # at constant temperature
    assert math.isclose(left / slow, C.reserve_no_heat(7, 4.5), rel_tol=1e-3)


def test_risk_of_a_second_test_by_random_plants():
    rng = random.Random(6)
    for k in (C.K95, 1.96):
        yes = 0
        for _ in range(60000):
            for _ in range(2):
                r = C.decide(rng.gauss(0, 1), 1, 0, k)
                if r != "undecided":
                    break
            yes += r == "accept"
        assert abs(yes / 60000 - C.risk_with_repeats(k, 2)) < 0.004


def test_product_slope_is_the_sum_of_its_three_parts():
    s = {(r["T"], round(r["y"], 3)): r for r in C.table("sensitivity.csv")}
    a, b = s[25, .92], s[25, .94]
    parts = (math.log(b["recovery"] / a["recovery"])
             + math.log(b["feed"] / a["feed"]) - math.log(.94 / .92)) / 2
    assert math.isclose(parts, C.slopes()[1], rel_tol=0.01)


def test_recovery_hardly_follows_the_air_flow():
    full, less = C.table("air.csv")
    assert full["steady"] == less["steady"] == 1
    assert math.isclose(less["feed"] / full["feed"], 0.9, abs_tol=1e-3)
    assert abs(less["recovery"] / full["recovery"] - 1) < 0.005


def test_runs_without_failure_by_random_trials():
    rng, p = random.Random(1), C.p_upper(10)
    hits = sum(all(rng.random() > p for _ in range(10)) for _ in range(40000))
    assert abs(hits / 40000 - 0.05) < 0.004
    mean = C.mtbf_lower(72)
    long = sum(rng.expovariate(1 / mean) > 72 for _ in range(40000))
    assert abs(long / 40000 - 0.05) < 0.004
    assert C.trials(.05) == 59 and (1 - .05)**58 > .05 >= (1 - .05)**59


def test_three_readings_give_back_the_exponential():
    y = [93.4 - 3.4 * math.exp(-t / 25.4) for t in (0, 20, 40)]
    assert math.isclose(C.final_value(*y), 93.4, abs_tol=1e-9)
    assert math.isclose(C.time_constant(*y, 20), 25.4, rel_tol=1e-9)


def test_mean_of_a_correlated_record():
    rng, theta, length = random.Random(2), 12.0, 60
    a = math.exp(-1 / theta)
    means = []
    for _ in range(12000):
        x, total = rng.gauss(0, 1), 0.0
        for _ in range(length):
            new = a * x + math.sqrt(1 - a * a) * rng.gauss(0, 1)
            total += (x + new) / 2
            x = new
        means.append(total / length)
    assert math.isclose(spread(means)[1], C.u_mean(1, theta, length),
                        rel_tol=0.03)
    # long record: the simple relation; short record: one reading
    assert math.isclose(C.u_mean(1, 1, 1e4), math.sqrt(2e-4), rel_tol=1e-3)
    assert math.isclose(C.u_mean(1, 1, 1e-3), 1, rel_tol=1e-3)


def test_recovery_uncertainty_by_random_readings():
    rng, d = random.Random(3), C.DAY1
    a, b, both = [], [], []
    for _ in range(40000):
        r = dict(d, y=d["y"] + rng.gauss(0, C.U_Y),
                 yw=d["yw"] + rng.gauss(0, C.U_YW),
                 flow=d["flow"] * (1 + rng.gauss(0, C.U_FLOW)),
                 feed=d["feed"] * (1 + rng.gauss(0, C.U_FEED)))
        a.append(C.recovery_flows(r))
        b.append(C.recovery_fractions(r))
    u1 = C.u_recovery_flows(C.recovery_flows(d))
    u2 = C.u_recovery_fractions(d)[0]
    m, um = C.weighted(C.recovery_flows(d), u1, C.recovery_fractions(d), u2)
    w = u2**2 / (u1**2 + u2**2)
    both = [w * x + (1 - w) * y for x, y in zip(a, b)]
    assert math.isclose(spread(a)[1], u1, rel_tol=0.03)
    assert math.isclose(spread(b)[1], u2, rel_tol=0.03)
    assert math.isclose(spread(both)[1], um, rel_tol=0.03)
    # no other weight is better
    for v in (w - .1, w + .1):
        assert (v * u1)**2 + ((1 - v) * u2)**2 > um**2


def test_flow_and_energy_share_the_meter_error():
    rng = random.Random(4)
    v = [rng.gauss(0, C.U_FLOW) for _ in range(40000)]
    e = [(1 + rng.gauss(0, C.U_POWER)) / (1 + x) - 1 for x in v]
    mv, sv = spread(v)
    me, se = spread(e)
    r = sum((x - mv) * (y - me) for x, y in zip(v, e)) / len(v) / sv / se
    assert abs(r + C.U_FLOW / math.hypot(C.U_FLOW, C.U_POWER)) < 0.01


def test_air_factor_counts_moles_and_power_adds_small_steps():
    def moles(d):
        return (d["P"] - d["pw"]) * 1000 / (C.R * d["T"])

    def work(d):                           # integral of v dP, isentropic
        n, p, w = 20000, d["P"], 0.0
        h = math.log(C.P_OUT / p) / n
        for i in range(n):
            q = p * math.exp((i + .5) * h)
            w += (p / q)**(1 / 1.4) * q * h
        return w
    air = C.correction(C.DAY1, *C.slopes())[0]
    assert math.isclose(air, moles(C.REF) / moles(C.DAY1), rel_tol=1e-9)
    assert math.isclose(C.power_factor(C.DAY1), work(C.REF) / work(C.DAY1),
                        rel_tol=1e-6)
    same = C.correction(C.REF, *C.slopes())
    assert all(math.isclose(x, 1) for x in same)


def test_decision_and_chance_of_acceptance_by_random_tests():
    rng, u = random.Random(5), 0.38
    for true in (42.0, 43.0):
        yes = sum(C.decide(rng.gauss(true, u), u, 42.0) == "accept"
                  for _ in range(40000)) / 40000
        assert abs(yes - C.chance_accept(true, u, 42.0)) < 0.008
    v, s = C.corrected(C.DAY1, C.U_FLOW, C.U_Y, C.HOURS1)[:2]
    assert C.decide(v, s, C.LIMIT_FLOW) == "undecided"
    v, s = C.corrected(C.DAY2, C.U_REFMETER, C.U_Y2, C.HOURS2)[:2]
    assert C.decide(v, s, C.LIMIT_FLOW) == "accept"


def test_cold_start_ends_at_the_steady_state_of_the_simulator():
    last = C.table("startup.csv")[-1]
    # companion/psa/expected/table_feed_temperature.txt, feed 25 C
    assert abs(last["made"] - 0.930) < 5e-4
    assert abs(last["recovery"] - 0.594) < 1e-3
    assert all(r["steady"] == 1 for r in C.table("sensitivity.csv"))


def test_profiles_have_the_stored_mean_temperature():
    rows = C.table("startup.csv")
    for r in C.table("profile.csv"):
        mean = sum(v for k, v in r.items() if k != "h") / 20
        assert abs(mean - C.at(rows, r["h"], "T")) < 0.02


def test_first_cycles_of_the_stored_start_up():
    rows = startup38.follow(hours=0.08)
    for got, kept in zip(rows, C.table("startup.csv")):
        assert math.isclose(got[1], kept["made"], rel_tol=1e-4)
        assert math.isclose(got[3], kept["T"], rel_tol=1e-4)


def test_tank_of_the_project_agrees_with_the_design():
    # the relations of this chapter against receiver26 used by the design
    d = {k: C.read("design", k) for k in (
        "oxygen_tank_volume", "oxygen_tank_start", "demand_design_peak",
        "oxygen_tank_pressure_needed", "site_herat_temperature_hot",
        "oxygen_tank_time_peak", "oxygen_tank_time_adiabatic",
        "oxygen_tank_time_cooling", "plant_restart_time")}
    p1, p2 = d["oxygen_tank_start"], d["oxygen_tank_pressure_needed"]
    warm = C.reserve_minutes(d["oxygen_tank_volume"], p1, p2,
                             d["demand_design_peak"],
                             d["site_herat_temperature_hot"])
    cold = warm * C.reserve_no_heat(p1, p2)
    assert abs(warm - d["oxygen_tank_time_peak"]) < 0.1
    assert abs(cold - d["oxygen_tank_time_adiabatic"]) < 0.1
    assert cold < d["plant_restart_time"] < d["oxygen_tank_time_cooling"] < warm


def test_tank_time_scales_with_the_absolute_temperature():
    # energy balance with heat from the wall (h A = 130 W/K), small steps
    def minutes(start):
        T, V = start, 7.0
        n = 7e5 * V / (C.R * T)
        out = 33.54 * 101325 / (C.R * 273.15) / 3600
        t, dt = 0.0, 0.1
        while n * C.R * T / V > 5.4e5:
            T += dt * (-out * C.R * T + 130 * (start - T)) / (n * 2.5 * C.R)
            n -= out * dt
            t += dt
        return t / 60
    cool, hot = minutes(293.15), minutes(315.15)
    assert abs(C.tank_time_hot(cool, 20, 42) - hot) < 0.02
    assert abs(hot - C.read("design", "oxygen_tank_time_cooling")) < 0.1
