"""Hand calculations, second routes, and the agreement of drawings and lists (appendix E)."""
import itertools
import math

import pytest

from app_e import lists as li
from app_e import plant as pl
from bookdata import constant
from ch05.thermo5 import stage_work
from ch06.gasflow import valve_mass_flow
from ch28 import sequence as seq

D = pl.plant()


def test_streams_close_for_every_gas():
    for f, w, p in ((constant("air_oxygen"), D["y_W"], D["y_P"]), (constant("air_argon"), D["ar_W"], D["ar_P"])):
        assert math.isclose(f * D["F"], w * D["W"] + p * D["P"], rel_tol=1e-12)
    assert math.isclose(D["F"], 11 * D["P"])                         # the air factor of the data sheet
    assert 0 < D["ar_W"] < constant("air_argon")


def test_feed_by_hand():
    f = pl.feed(10, 0.9, 0.45, 0.2)                                    # 9 of O2 out, 20 in, 100 of air
    assert math.isclose(f, 100)
    assert pl.waste(f, 10, 0.2, 0.9) == (pytest.approx(90), pytest.approx(11 / 90))


def test_suction_volume_against_the_design_program():
    assert math.isclose(D["suction"], D["F"] * pl.design("site_herat_free_air_hot"), rel_tol=2e-4)


def test_power_against_chapter_5_per_mole():
    mol = D["F"] * 1000 / 22.414 / 3600 * (1 + D["w1"] / 18.015 / (D["F"] / 22.414))
    work = stage_work(D["hot"] + 273.15, D["ratio"], 0.76)
    assert math.isclose(D["power"], mol * work / 1000, rel_tol=2e-3)


def test_diameter_and_velocity_are_inverse():
    x = D["lines"]["L-102"]
    assert math.isclose(math.pi / 4 * (x["bore"] / 1000) ** 2 * x["vmax"] * 3600, x["vol"])
    assert all(x["v"] <= x["vmax"] for x in D["lines"].values())


def test_kv_against_chapter_6():
    """Chapter 6 gives the flow for a Kv; here the Kv comes from the flow."""
    got = valve_mass_flow(D["kv_feed"], D["p3"] * 1e5, (D["p3"] - 0.2) * 1e5, 0.7, 313.15, D["M_F"] / 1000, 1.4) * 3600
    assert math.isclose(got, D["F_open"] / 22.414 * D["M_F"], rel_tol=1e-3)


def test_receiver_by_steps_of_one_second():
    """Second route: follow the pressure of a vessel of the calculated size through one cycle."""
    p, low, high = D["p3"], 99, 0
    for t in range(700):
        on = any(a <= (t / 10) % 70 < b for a, b in ((0, 30), (35, 65)))
        p += (D["F"] - on * D["F_open"]) / 36000 * pl.P0 / D["V101"] * 313.15 / 273.15
        low, high = min(low, p), max(high, p, D["p3"])
    assert math.isclose(high - low, 0.3, rel_tol=0.01)
    assert math.isclose(p, D["p3"], abs_tol=1e-9)                      # the cycle closes


def test_power_triangle():
    p, q, s, i = pl.total_load([(30, 0.6), (40, 1.0)], 400)          # Q 40, P 70
    assert math.isclose(q, 40) and math.isclose(s, math.hypot(70, 40))
    assert math.isclose(i, s * 1000 / 692.82, rel_tol=1e-4)


def test_three_phase_power_is_constant_in_time():
    """Second route to sqrt(3) U I cos phi: add the instantaneous powers of the three phases."""
    u, i, phi = 400 / math.sqrt(3) * math.sqrt(2), 91 * math.sqrt(2), math.acos(0.86)
    for t in (0.0, 0.4, 1.7):
        p = sum(u * math.sin(t - k * 2 * math.pi / 3) * i * math.sin(t - k * 2 * math.pi / 3 - phi) for k in range(3))
        assert math.isclose(p, math.sqrt(3) * 400 * 91 * 0.86, rel_tol=1e-9)


def test_modules_by_hand():
    assert pl.modules(10, 0.2, 4) == 3 and pl.modules(11, 0.2, 4) == 4 and pl.modules(1, 0.2, 4) == 1


def test_open_times_against_the_table():
    assert pl.open_time("feed_A") == 30 and pl.openings("purge") == 2 and pl.openings("equal") == 2
    assert pl.openings("vent_B") == 1


def test_no_forbidden_valve_state_and_safe_state():
    assert not any(seq.forbidden(s) for _, s in seq.STEPS)
    unpowered = {k for k in seq.VALVES if li.VALVES[k][3] == "open"}
    assert unpowered == {"vent_A", "vent_B"} and not seq.forbidden(unpowered)


def test_drawings_and_lists_carry_the_same_tags():
    on = set().union(*(li.drawn(s) for s in li.SHEETS))
    reg = li.registry(D)
    assert on - reg == set() and reg - on == set()
    assert li.drawn("app-e-pfd") <= reg


def test_the_comparison_finds_a_missing_tag(monkeypatch):
    monkeypatch.setitem(li.HAND, "HV-999", "x")
    assert "HV-999" in li.registry(D) - set().union(*(li.drawn(s) for s in li.SHEETS))


def test_every_cause_and_action_has_a_row_in_a_list():
    reg = li.registry(D) | set(li.switches())
    for _, tags, _, _ in li.matrix().values():
        assert all(t.split(" ")[0] in reg for t in tags)
    assert all(t in reg for _, ts in li.ACTS.values() for t in ts)


def test_matrix_has_no_empty_column_and_no_silent_row():
    m = li.matrix()
    assert all(any(m[c][2][e] for c in m) for e in li.EFFECTS)
    assert all(p for *_, p in m.values())


def test_single_causes_fix_every_combination():
    """OR logic: the answer to 2^n combinations is the OR of n rows."""
    m = {k: v[2] for k, v in li.matrix().items()}
    alone = {c: li.effects([c], m) for c in m}
    n = 0
    for r in range(len(m) + 1):
        for cs in itertools.combinations(m, r):
            n += 1
            assert li.effects(cs, m) == {e: any(alone[c][e] for c in cs) for e in li.EFFECTS}
    assert n == 2 ** len(m) == 32768


def test_every_limit_has_a_row():
    """The first check on paper: a limit without a row is a number that nobody answers."""
    seen = [t for _, tags, _, _ in li.matrix().values() for t in tags]
    assert all(t in seen for t, v in li.INSTRUMENTS.items() if v[4])
    assert seen.count("PT-302") == 2                                   # low calls the backup, high does not


def test_water_by_hand():
    assert D["sep"] == 0 and math.isclose(D["dry"], D["cond"])        # 11.9 kPa < 13.6 kPa
    assert D["sep_wet"] == pytest.approx(6.98, abs=0.02) and D["dry_wet"] == pytest.approx(1.34, abs=0.02)
    assert pl.vapour(D) == pytest.approx(1.28 * 840 / 90.1, abs=0.05)


def test_cold_day_flow_by_hand():
    assert D["C101"] == 500 and D["cold_flow"] == pytest.approx(500 * 0.8892 * 273.15 / 258.15, rel=1e-3)
    assert pl.design("compressor_delivery_cold") > 0.9 * D["cold_flow"]
    # the tank of the book needs more than its beds can give in Herat; the beds of this plant give enough
    need = pl.design("pipeline_tank_pressure_needed")
    assert need == pytest.approx(D["amb"] + 4.2 + 0.3, abs=0.01)
    assert pl.design("product_pressure_min_herat") < need < D["p5"]


def test_fatigue_of_the_books_vessel_by_hand():
    """Crown weld, class 90/1.35: 21.25 MPa of hoop stress at 4.886 bar, K = 2; slope 3 above 49.1 MPa."""
    swing, per_bar, stress, n, years = pl.fatigue(D)
    assert swing == pytest.approx(7.00) and per_bar == pytest.approx(2 * 21.25 / 4.886, rel=1e-3)
    assert stress > 49.1 and n == pytest.approx(2e6 * (66.67 / stress) ** 3, rel=1e-3)
    assert years < 10 < pl.design("vessel_life_crown_herat")


def test_false_alarm_by_counting():
    """Second route: a grid of all pairs of errors in the square -1..1."""
    x = [(i + 0.5) / 200 - 1 for i in range(400)]
    for limit in (1.0, 1.5):
        far = sum(abs(a - b) > limit for a in x for b in x) / 400 ** 2
        assert far == pytest.approx(pl.false_alarm(limit, 1), abs=0.005)


def test_isolation_never_depends_on_the_control_analyser_alone():
    m = li.matrix()
    assert all("AT-302" in tags for k, (_, tags, e, _) in m.items() if any("AT-30" in t for t in tags) and e["isolate"])
    assert li.INSTRUMENTS["AT-302"][6] == "LS-301" and li.INSTRUMENTS["AT-301"][6] == "UC-101"


def test_kabul_same_compressor():
    k = pl.plant("kabul")
    assert math.isclose(k["V301"], D["V301"])
    assert 34 * D["suction"] / k["suction"] < pl.design("demand_design_peak")
