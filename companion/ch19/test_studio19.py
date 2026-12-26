"""The studio of Part 3 by second routes.  pytest companion/ch19"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from ch06 import gasflow  # noqa: E402
from ch19 import studio19 as s  # noqa: E402

D = s.load()
ROWS = {k: s.printed(r) for k, r in D.items()}


def test_every_run_is_there_and_steady():
    for job in s.JOBS + s.CHECK + s.LAST + s.PROOF:
        r = D[s.key(*job)]
        assert r["steady"] and abs(r["purity"] - s.PURITY) < 5e-4


def test_hand_formulas_give_the_values_of_the_simulator():
    for k, r in D.items():
        assert abs(s.energy(ROWS[k]["psi"], r["P"]) / r["energy"] - 1) < 3e-3
        assert abs(s.zeolite(ROWS[k]["n"]) / r["bed_size"] - 1) < 6e-3


def test_choice_is_the_cheapest_allowed_setting():
    allowed = {s.key(*j): s.cost(ROWS[s.key(*j)]) for j in s.CHECK
               if ROWS[s.key(*j)]["tank"] >= s.TANK_NEED}
    assert min(allowed, key=allowed.get) == s.key(38, 1.0, 5.5)
    assert ROWS[s.key(38, 1.0, 5.0)]["tank"] < s.TANK_NEED


def test_one_at_a_time_ranks_the_times_wrongly():
    c = {t: s.cost(ROWS[s.key(t, 1.5, 6.0)]) for t in (28.0, 38.0)}
    assert c[28.0] < c[38.0]
    c = {t: s.cost(ROWS[s.key(t, 1.0, 5.5)]) for t in (28.0, 38.0)}
    assert c[38.0] < c[28.0]


def test_present_value_by_adding_the_years():
    paid = sum(s.HOURS * s.PRICE_E / 1.08**y for y in range(1, 11))
    assert math.isclose(paid, s.worth())


def test_lifting_velocity_against_chapter_6():
    here = s.lift_velocity(1.85)[0]
    there = gasflow.lift_velocity(1.85e5, 298.15, s.D_P, s.EPS, 1035.0)
    assert abs(here / there - 1) < 0.02


def test_inlet_velocity_is_an_upper_bound_of_the_recorder():
    for job in s.LAST[1:] + [(38.0, 1.0, 5.5, 5.0)]:
        r = D[s.key(*job)]
        u = s.inlet_velocity(job[3] * 1e-5, job[2], ROWS[s.key(*job)]["start"])
        seen = r["lift"]["pressurise"]["u"]
        assert 0.8 * u < seen < u
    assert all(v["ratio"] < s.LIMIT
               for v in D[s.key(*s.LAST[1])]["lift"].values())


def test_purge_of_the_valve_against_the_simulator():
    for k, r in D.items():
        high = s.purge_ratio(ROWS[k])[2] / r["purge_ratio"]
        assert 1.0 < high < 1.17, k         # P_H is above the mean pressure


def test_error_of_the_rule_needs_both_changes():
    err = {}
    for t, x in ((20.0, 1.0), (38.0, 1.5), (38.0, 1.0)):
        rule = s.product_rule(D, t, x, 5.5)["psi"]
        err[t, x] = abs(rule / ROWS[s.key(t, x, 5.5)]["psi"] - 1)
    assert err[38.0, 1.0] > 3 * max(err[20.0, 1.0], err[38.0, 1.5])
    # the smaller valve hurts at 20 s and helps at 38 s
    psi = {k: ROWS[s.key(*k, 5.5)]["psi"] for k in
           ((20.0, 1.0), (20.0, 1.5), (38.0, 1.0), (38.0, 1.5))}
    assert psi[20.0, 1.0] < psi[20.0, 1.5]
    assert psi[38.0, 1.0] > psi[38.0, 1.5]


def test_outside_check_can_refuse_the_answer():
    e = s.energy(ROWS[s.key(*s.LAST[1])]["psi"], 5.5)
    ok = [f for f in (0.60, 0.61, 0.65, 0.66, 0.67, 0.71, 0.75, 0.95)
          if s.MAKER[0] <= e / f <= s.MAKER[1]]
    assert ok == [0.61, 0.65, 0.66]
    assert s.MARGIN < s.F_RANGE[0]


def test_least_feed_pressure_against_two_full_runs():
    low, high = (ROWS[s.key(*j)] for j in s.PROOF)
    assert low["tank"] < s.TANK_NEED <= high["tank"]
    assert low["P"] < s.least_feed(D) < high["P"]
