"""The design studio of Part 2: hand values, second routes, and the claims of the model answer."""
import math

import numpy as np
import pytest

from ch13 import studio13 as s

A, B = s.OFFERS["A"], s.OFFERS["B"]
COLD, BACK = s.bed_temperature()


def test_sheet_and_working_capacity_by_hand():
    assert math.isclose(2.7 * 1.6 / 2.6, 1.66, abs_tol=5e-3) and math.isclose(2.3 * 0.62 / 1.62, 0.88, abs_tol=5e-3)
    # B: 2.3 x 0.62 x 4.685 / 4.0033 - 2.3 x 0.62 x 0.78 / 1.5001
    assert math.isclose(s.bed(B, s.T_FEED, heat=False)["dq"], 0.927, abs_tol=2e-3)
    assert math.isclose(s.bed(A, s.T_FEED, heat=False)["dq"], 0.859, abs_tol=2e-3)


def test_best_constant_by_search():
    """The largest working capacity of one gas, found by search, lies at 1/sqrt(p_H p_L)."""
    b = np.linspace(0.1, 3, 20001)
    f = b * s.HIGH[0] / (1 + b * s.HIGH[0]) - b * s.LOW[0] / (1 + b * s.LOW[0])
    assert math.isclose(b[f.argmax()], 0.523, abs_tol=1e-3)


def test_swing_closes_the_heat_balance():
    for o in (A, B):
        for T in (COLD, 298.15, 323.15):
            r = s.bed(o, T)
            heat = o["Qn"] * r["dq"] + o["Qo"] * r["oxygen"]
            assert math.isclose(heat, s.C_S * r["dT"], rel_tol=1e-9)


def test_front_lag_against_integration():
    """Second route: step the uptake equation of the front in time from 1.28 % of the feed loading; the
    area between 1 and the curve, not the formula, gives the stoichiometric time."""
    r = s.bed(B, COLD)
    k, R, xi, dt = r["k"], r["r"], s.Y_LIMIT / s.Y_N, 1e-4
    area = 0.0
    x = xi
    while x < 1 - 1e-7:
        area += (1 - x) * dt
        x += dt * k * (x / (R + (1 - R) * x) - x)
    x, before = xi, 0.0                                         # what has already passed the outlet
    while x > 1e-9:
        before += x * dt
        x -= dt * k * (x / (R + (1 - R) * x) - x)
    assert math.isclose(area - before, r["lag"], rel_tol=2e-3)


def test_claims_of_the_answer():
    span = np.linspace(COLD, 323.15, 60)
    need = {n: max(s.bed(o, T)["safe"] for T in span) for n, o in s.OFFERS.items()}
    room = s.HEIGHT - 0.10
    assert need["B"] < 0.75 < room < need["A"]
    assert room < s.bed(A, COLD)["length"]                       # not even without margins
    assert s.bed(dict(A, d=B["d"]), COLD)["safe"] > room         # one change: the pellet is not the reason
    assert s.bed(A, 273.15 + 14.2)["safe"] < room < s.bed(A, 273.15 + 13.8)["safe"]
    assert s.bed(A, 323.15)["dq"] > s.bed(B, 323.15)["dq"]       # the order turns in a warm bed
    assert 1.05 * s.U / s.drop(B)[1] < 0.70
    assert s.bed(B, 273.15 - 7)["safe"] < 0.75 and s.bed(B, 273.15 - 17)["safe"] < room      # colder than the law says


def test_other_readings_keep_the_choice():
    """2.8 C read as the end of adsorption; and what task 3 leaves out is covered by half of k."""
    for o, need in ((A, 1.05), (B, 0.72)):
        T = s.solve(lambda x: x + s.bed(o, x)["dT"] / 2 - COLD, COLD - 20, COLD)
        assert math.isclose(s.bed(o, T)["safe"], need, abs_tol=6e-3)
        film, spread, beta, length = s.neglected(o, COLD)
        assert film + spread - 1 < 1.15 and beta < 1 and length < s.bed(o, COLD)["safe"]


def test_lifting_velocity_closes_ergun():
    for p in (3.4, 6.0):
        a, b, _, u = s.ergun(B, p, s.T_FEED)
        assert math.isclose(a * u + b * u * u, s.RHO * 9.80665, rel_tol=1e-9)


def test_guard_layer():
    g = s.guard()
    assert g["theta"] * g["volumes"] < 1 and 0.09 < g["thick"] < 0.10
    assert math.isclose(g["per_day"], 0.227, abs_tol=2e-3)
    assert math.isclose(BACK, 0.95 / 0.0838 - 1, rel_tol=1e-9)


def test_cyclic_bed_prefers_b():
    """The second route: same bed, same cycle, no mean temperature given."""
    pytest.importorskip("scipy")
    r = {n: s.stored(n, 2) for n in s.CASES}
    assert all(abs(v["err"]) < 0.01 for v in r.values())
    assert all(max(v["lift"]) < 0.70 for v in r.values())                   # no step lifts the bed
    assert r["B3"]["purity"] > 0.99 > r["A3"]["purity"]                     # one change: the zeolite
    assert min(r["B2.5"]["purity"], r["A4"]["purity"], r["A3.5 long"]["purity"]) > 0.99
    assert r["B2.5"]["recovery"] > max(r["A4"]["recovery"], r["A3.5 long"]["recovery"]) + 0.02


def test_fast_filling_would_lift_the_bed():
    pytest.importorskip("scipy")
    keep = np.load(s.STORE)
    _, r = s.cyclic("B3", [keep[f"B3_{j}"] for j in range(6)], cycles=1, steps=s.FAST)
    assert r["lift"][1] > 1
