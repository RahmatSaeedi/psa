"""Studio of chapter 30: hand chains with rounded values and second routes."""
import math
import random

import pytest

from ch30 import ch30_pipeline as pipe
from ch30 import studio30 as s

D = s.demand()
P1 = s.pressure(s.HEIGHT)
BASIS = s.nm3h(D["basis"])
PMIN = P1 + s.P_SET + s.D_REG


def test_demand_by_hand():
    hour = 1.28 * (120.8 * 1.04 + 32) / 0.95
    spread = math.sqrt(1.28 * 429.8) / 0.95
    assert D["basis"] == pytest.approx(hour + 1.645 * spread, rel=1e-3)
    assert BASIS == pytest.approx(14.15, abs=0.01)


def test_level_by_drawing_patients():
    """The normal level of the wards is passed about 5 % of the time."""
    rnd, limit, over = random.Random(5), s.exact_level()[1], 0
    for _ in range(20000):
        over += sum(v * sum(rnd.random() < a for _ in range(n))
                    for n, a, v in s.WARDS.values()) > limit
    assert 0.03 < over / 20000 < 0.07
    assert abs(s.exact_level()[0] - limit) < 5


def test_two_trains_pass_the_outbreak_peak_and_three_small_ones_do_not():
    peak = s.nm3h(D["surge_peak"])
    assert 3 * 7.5 < peak < 2 * 15
    assert s.capacity(BASIS, s.nm3h(D["surge"]), 3) < 7.5


def test_intake_by_counting_moles():
    v = s.intake(158.5, P1, s.T_HOT, s.PW)
    dry = (P1 - s.PW) * 1000 * v / (s.R * s.T_HOT)
    assert dry * s.VN == pytest.approx(158.5, rel=1e-3)


def test_pressure_against_steps_of_air():
    """Weight of the air column added metre by metre."""
    p, h = 101325.0, 0.5
    while h < 2600:
        p -= p * 0.0289644 * 9.80665 / (8.31446 * (288.15 - 0.0065 * h))
        h += 1
    assert P1 * 1000 == pytest.approx(p, rel=1e-3)


def test_shaft_power_by_integration():
    """Ideal work = integral of V dP along P V^1.4 = constant."""
    p1, p2 = P1 - s.DPF, P1 + s.P_OUT
    n, vol = 20000, 290 / 3600
    dp = (p2 - p1) / n
    work = sum(vol * (p1 / (p1 + (i + 0.5) * dp))**(1 / 1.4) * dp for i in range(n))
    assert s.shaft(290, P1, s.T_HOT) == pytest.approx(work / s.ETA, rel=1e-3)


def test_motor_decision():
    kh = s.motor_factor(s.HEIGHT)
    shaft = s.shaft(290, P1, s.T_HOT)
    assert 30 * kh < shaft < 37 * kh
    assert 30 * kh * 1.063 < shaft                 # not even with the credit for 31 C
    assert s.shaft(240, P1, s.T_HOT) < 30 * kh     # the seller's own pair does fit


def test_tank_cools_step_by_step():
    """Energy balance without heat gives the same time as the closed form."""
    v, t, flow = 3.0, s.T_HOT, BASIS / 3600 / s.VN
    n, time, dt = s.P_ON * 1000 * v / (s.R * t), 0.0, 0.05
    while n * s.R * t / v > PMIN * 1000:
        t -= flow * s.R * t / (n * 2.5 * s.R) * dt
        n -= flow * dt
        time += dt
    assert time / 60 == pytest.approx(s.tank_minutes(3, s.P_ON, PMIN, s.T_HOT, BASIS, False), abs=0.05)
    assert time / 60 < 12 < s.tank_minutes(3, s.P_ON, PMIN, s.T_HOT, BASIS)
    assert s.tank_minutes(4, s.P_ON, PMIN, s.T_HOT, BASIS, False) > 12


def test_generator_limits_hold_at_equality():
    g = s.generator(37, s.shaft(290, P1, s.T_HOT), 0.93, 0.85, 5, 0.80, 7.5, 2600, 31)
    assert 0.2 / (0.2 + g["start"] / g["s_start"]) == pytest.approx(0.25)
    assert g["engine"] * 0.8 * g["ke"] == pytest.approx(g["real"])
    assert 60 < g["engine"] < 80 and g["engine"] > g["start"] > g["alternator"]


def test_pipe_loss_with_the_expanding_gas():
    """The squares relation against the simple one at the mean pressure."""
    flows, _ = s.pipe_flows()
    loss = s.path_loss((28, 28, 22), flows, P1)
    start = (P1 + 385) * 1000              # second source: 4.20 - 0.20 - 0.15 bar gauge
    simple = pipe.drop(start - loss[0] * 5e4, 70, 0.0262, flows["main"])
    assert loss[0] * 1e5 == pytest.approx(simple, rel=1e-3)
    assert sum(s.path_loss((22, 22, 22), flows, P1)) > 0.15 > sum(s.path_loss((28, 22, 22), flows, P1))


def test_outbreak_refuses_the_riser_of_22():
    """Check D with 15 % more loss: the choice passes, a riser of 22 does not."""
    f, _ = s.pipe_flows()
    f = {"main": f["main"] + 90 / 0.95 - s.GROWTH * 62 + 50, "riser": f["riser"] + 90 / 0.95,
         "icu": f["icu"]}
    choice, riser = (sum(s.path_loss(z, f, P1, 1.15)) for z in ((28, 28, 22), (28, 22, 22)))
    assert choice < 0.15 < riser
    # by hand: the loss of the inlet density, 8 f rho L Q^2 / (pi^2 D^5), section by section
    start, hand = (P1 + 385) * 1000, 0.0
    for (name, length), size in zip(s.PATHS, (28, 22, 22)):
        hand += 1.15 * pipe.drop(start - hand, length, pipe.BORE[size], f[name])
    assert riser * 1e5 == pytest.approx(hand, rel=0.02)


def test_cylinders_cover_the_day_of_high_use():
    """53 are enough for the mean day only; 65 also for the day passed by 5 % of days."""
    mean, high = s.nm3h(D["day"]), s.nm3h(D["day"] + 1.645 * D["s"])
    assert 53 * 6.71 / mean > 36 > 53 * 6.71 / high
    assert 65 * 6.71 / high > 36 > 64 * 6.71 / high
