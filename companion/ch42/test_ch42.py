"""Tests of chapter 42. The runs of the simulator are read from expected/runs.json;
one short run repeats a piece of the calculation."""
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from ch42 import diagnosis as d                                # noqa: E402
from ch42 import project42 as pr                               # noqa: E402
from ch42 import match_faults as m                             # noqa: E402
from ch42.faulty_plant import SPARE, Fault, FaultyPlant, example  # noqa: E402
from ch42.signatures import KEYS, RUNS, STATE                  # noqa: E402

with open(RUNS, encoding="utf-8") as fh:
    RUN = json.load(fh)


def test_z_by_random_errors():
    rng = np.random.default_rng(1)
    z = (rng.normal(0, 0.3, 200000) - rng.normal(0, 0.2, 200000)) / math.hypot(0.3, 0.2)
    assert abs(np.mean(abs(z) > 2) - 0.0455) < 0.003
    assert d.z_score(91.3, 91.5, 0.3, 0.2) == pytest.approx(-0.555, abs=1e-3)


def test_dilution_both_ways():
    f = d.leak_share(94.0, 91.3)
    assert d.diluted(94.0, f) == pytest.approx(91.3)


def test_flow_never_goes_below_the_floor():
    for k in (4, 6, 8, 16):
        assert RUN[f"flow+{k}"]["purity"] > d.purity_floor(RUN["healthy"]["purity"], k / 100)


def test_leak_formulas_against_the_simulator():
    c, A = example(), example().bed.area
    air = RUN["healthy"]["feed"] * A
    for x in (0.5, 1, 2, 3, 3.5, 4, 5, 6):
        lam = d.leak_share_of_air(x / 100, c.C_waste * A, c.P_feed, air, c.t_ad, c.t_cycle)
        r = RUN[f"waste {x:g}"]
        load = 100 * min(1, (1 + lam) / SPARE)
        assert abs(load - r["load"]) < 1.2
        assert abs(6 * d.receiver_ratio(SPARE - 1, lam) - r["receiver"]) < 0.1


def test_symmetry():
    g, one, both = RUN["healthy"], RUN["waste 1"], RUN["waste 1 both"]
    want = one["feed_1"] + one["feed_2"] - g["feed"]
    assert both["feed"] == pytest.approx(want, rel=0.003)
    assert abs(both["feed_1"] - both["feed_2"]) < 0.01
    assert abs(g["feed_1"] - g["feed_2"]) < 0.01


def test_closed_bed_derivatives_by_small_steps():
    bed = d.ClosedBed()
    P, h = 5e5, 50.0
    free = bed.eps / (d.R * bed.T)
    slope = (bed.content(P + h) - bed.content(P - h)) / (2 * h)
    assert slope == pytest.approx(free * (1 + bed.ratio(P)), rel=1e-5)
    warm, cold = d.ClosedBed(T=bed.T + 0.01), d.ClosedBed(T=bed.T - 0.01)
    dn = (warm.content(P) - cold.content(P)) / 0.02
    assert -dn / slope == pytest.approx(bed.per_kelvin(P), rel=0.01)


def test_leak_time_by_small_steps():
    bed = d.ClosedBed()
    P, t, dt, C = 6e5, 0.0, 0.002, 1e-6 / 0.2356
    while P > 5e5:
        P -= C * P / (bed.eps / (d.R * bed.T) * (1 + bed.ratio(P))) * dt
        t += dt
    assert t == pytest.approx(bed.leak_time(6e5, 5e5, C), rel=1e-3)


def test_slope_ratio_by_small_steps():
    b = d.nitrogen_b(298.15)

    def q(p):
        return b * p / (1 + b * p)

    pH, pL, h = 4.685e5, 0.811e5, 10.0
    num = (q(pL + h) - q(pL - h)) / (q(pH + h) - q(pH - h))
    assert d.slope_ratio(b, pH, pL) == pytest.approx(num, rel=1e-4)


def test_void_powers_by_small_steps():
    a, b = (d.ergun(0.3, e, 1.6e-3, 1.8e-5, 7.0) for e in (0.3901, 0.3899))
    step = math.log(0.3901 / 0.3899)
    for k in (0, 1):
        assert math.log(a[k] / b[k]) / step == pytest.approx(d.void_powers(0.39)[k], rel=1e-4)


def test_match_by_search():
    r, rows = m.table(RUN)
    s, size, cos, bad = rows["waste valve, bed 1"]
    grid = np.linspace(0, 3, 30001)
    J = ((np.array(r)[:, None] - np.outer(s, grid)) ** 2).sum(0)
    assert grid[J.argmin()] == pytest.approx(size, abs=1e-3)
    assert J.min() == pytest.approx(bad, rel=1e-4)
    assert bad == min(v[3] for v in rows.values())


def test_size_uncertainty_and_misfit_by_random_errors():
    s = np.array([-4.2, 4.2, 0, 6.3, -0.1, -0.1])
    rng = np.random.default_rng(2)
    r = 1.2 * s + rng.normal(size=(100000, 6))
    size = r @ s / (s @ s)
    assert size.std() == pytest.approx((s @ s) ** -0.5, rel=0.01)
    J = (r * r).sum(1) - (r @ s) ** 2 / (s @ s)
    assert J.mean() == pytest.approx(5, rel=0.02)
    assert np.mean(J > 11.07) == pytest.approx(0.05, abs=0.003)


def test_the_cause_is_found_with_other_reading_errors():
    rng = np.random.default_rng(3)
    for case, want in (("waste 3.5", "waste valve, bed 1"), ("dead 5", "dead zeolite")):
        for _ in range(200):
            noise = rng.normal(size=6) * m.UNCERTAIN
            rows = m.table(RUN, case, noise)[1]
            assert min(rows, key=lambda k: rows[k][3]) == want


def test_a_large_fault_fits_no_small_signature():
    rows = m.table(RUN, "dead 10", (0,) * 6)[1]
    assert min(v[3] for v in rows.values()) > 100


def test_shortest_cycle_against_the_simulator():
    c, A = example(), example().bed.area
    g = RUN["healthy"]
    waste = (g["feed"] - c.product_flow) * A * c.t_cycle
    t = waste / ((SPARE * g["feed"] - c.product_flow) * A)
    assert t == pytest.approx(80.5, abs=0.1)
    assert RUN["t 29"]["load"] > 99.5 and RUN["healthy"]["load"] < 95


def test_repeat_one_cycle_of_the_healthy_plant():
    from psa.parameters import Cycle
    kept = np.load(STATE)
    c = example()
    pl = FaultyPlant(c, Fault(), SPARE * RUN["healthy"]["feed"])
    pl.set_state(tuple(kept[k] for k in KEYS), Cycle())
    pl.product_flow, pl.cy = c.product_flow, c
    air = 0.0
    for _ in range(2):
        log = pl.half()
        air += log["feed"].sum() if np.ndim(log["feed"]) else log["feed"]
        pl.refill(log)
        pl.exchange()
    assert air / c.t_cycle == pytest.approx(RUN["healthy"]["feed"], rel=0.01)


def test_a_fault_of_bed_2_is_the_mirror_of_bed_1():
    a, b = m.readings(RUN["feed 3"]), m.readings(RUN["feed 3, bed 2"])
    for k, (x, y) in enumerate(zip(a, b)):
        assert x == pytest.approx(-y if k == 3 else y, abs=0.15 * m.UNCERTAIN[k])


def test_leaking_bed_takes_the_air_of_the_formula():
    g, c, A = RUN["healthy"], example(), example().bed.area
    for x in (2, 3, 3.5, 5):
        lam = d.leak_share_of_air(x / 100, c.C_waste * A, c.P_feed, g["feed"] * A, c.t_ad, c.t_cycle)
        r = RUN[f"waste {x:g}"]
        assert (r["feed_1"] - g["feed"]) / (2 * g["feed"]) == pytest.approx(lam, abs=0.003)
        assert r["feed_2"] < g["feed"]


def test_sum_of_squares_with_a_small_fault_by_random_errors():
    """A leak of 1 % (sum 6.1) and of 2 % (22.6), with reading errors added."""
    z = np.random.default_rng(4).normal(size=(200000, 6))
    for size, mean, share in ((0.0, 6, 0.05), (6.1, 12.1, 0.41), (22.6, 28.6, 0.966)):
        r = z.copy()
        r[:, 0] += math.sqrt(size)
        J = (r * r).sum(1)
        assert J.mean() == pytest.approx(mean, rel=0.01)
        assert np.mean(J > 12.59) == pytest.approx(share, abs=0.005)


def test_a_slow_thermometer_by_small_steps():
    tau, period, x, t, dt, top = 30.0, 86.0, 0.0, 0.0, 0.01, 0.0
    while t < 10 * period:
        x += (math.cos(2 * math.pi * t / period) - x) / tau * dt
        t += dt
        top = max(top, x) if t > 8 * period else 0.0
    assert top == pytest.approx(d.slow_thermometer(tau, period), abs=1e-3)


def test_spare_capacity_of_the_project_against_the_published_suction():
    """The design publishes the suction that is needed (with the tolerance of the plate) and the
    delivery on the cold day; both were calculated by other programs."""
    n = pr.numbers()
    need = pr.p("compressor_suction_needed") * (1 - pr.p("compressor_flow_tolerance"))
    assert 1 + n["hot"] == pytest.approx(pr.p("compressor_suction_flow") / need, rel=0.003)
    cold = pr.p("compressor_delivery_cold") * (1 - pr.p("compressor_air_lost")) / pr.p("feed_flow")
    assert 1 + n["cold"] == pytest.approx(cold, rel=0.003)


def test_project_differs_from_the_example():
    c = example()
    assert pr.p("valve_count_train") == 10
    assert pr.p("vessel_inner_diameter") > c.bed.diameter
    assert (pr.p("cycle_adsorb_time"), pr.p("cycle_equalise_time")) != (c.t_ad, c.t_eq)
    total = sum(pr.p(k) for k in ("cycle_pressurise_time", "cycle_adsorb_time", "cycle_equalise_time"))
    assert 2 * total == pr.p("cycle_time")


def test_tank_lag_by_small_steps():
    normal, tau = pr.tank_constant()
    y, dt = 0.0, 0.01
    for _ in range(2000):                                      # 20 min
        y += pr.p("train_capacity") / 60 / normal * (1 - y) * dt
    assert y == pytest.approx(1 - math.exp(-20 / tau), abs=1e-3)


def test_a_small_leak_leaves_two_valves():
    """At 2 % the true valve and the feed valve of the other bed both fit; the wrong
    one fits better in most cases."""
    rows = m.table(RUN, "waste 2", (0,) * 6)[1]
    good = sorted((k for k in rows if rows[k][3] < 11.07), key=lambda k: rows[k][3])
    assert good == ["feed valve, bed 2", "waste valve, bed 1"]
    assert d.match(rows[good[0]][0], rows[good[1]][0])[1] == pytest.approx(0.937, abs=2e-3)
    rng, right = np.random.default_rng(5), 0
    for _ in range(1000):
        q = m.table(RUN, "waste 2", rng.normal(size=6) * m.UNCERTAIN)[1]
        right += min(q, key=lambda k: q[k][3]) == good[1]
    assert 0.17 < right / 1000 < 0.25
