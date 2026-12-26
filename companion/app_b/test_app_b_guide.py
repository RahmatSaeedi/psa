"""Checks of appendix B. Seconds; nothing is written.

    python -m pytest companion/app_b -q
"""
import dataclasses
import inspect
import math
import os
import re

import numpy as np
import pytest

from app_b import guide, my_case, report, runs
from bookdata import ROOT, constant
from psa import cycle  # noqa: I001
from psa import Bed, Cycle, Sorbent, breakthrough, simulate
from psa.parameters import AIR, MOL_PER_NM3, R

Z = guide.runs()


def names(cls):
    return [f.name for f in dataclasses.fields(cls)]


def reference():
    path = os.path.join(ROOT, "appendices", "B", "_B-k-reference.qmd")
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def test_more_than_fifty_inputs():
    n = len(names(Sorbent)) + len(names(Bed)) + len(names(Cycle)) - 2
    n += len(inspect.signature(simulate).parameters) - 1
    assert n == 53


def test_reference_names_every_input_and_no_other():
    text = reference()
    parts = re.split(r"\{#tbl-app-b-(\w+)\}", text)
    tables = {parts[i + 1]: parts[i] for i in range(0, len(parts) - 1, 2)}
    span = re.compile(r"\[(\w+)\]\{\.ltr\}")
    for key, cls in (("sorbent", Sorbent), ("bed", Bed), ("cycle", Cycle)):
        first = " ".join(row.split("|")[1] for row in tables[key].splitlines()
                         if row.startswith("| ["))
        found = set(span.findall(first))
        if key == "cycle":              # one row stands for the five valves
            found |= set(runs.VALVES)
        assert found == set(names(cls)), key
    first = " ".join(row.split("|")[1] for row in tables["simulate"].splitlines()
                     if row.startswith("| ["))
    given = set(inspect.signature(simulate).parameters)
    assert set(span.findall(first)) == given - {"cycle", "cy", "c"}


def test_defaults_printed_in_the_tables():
    s, b, c = Sorbent(), Bed(), Cycle()
    assert s.qmax == pytest.approx(2.29, rel=2e-3)
    assert s.b0 == pytest.approx((6.70e-10, 2.89e-9, 2.89e-9), rel=3e-3)
    assert s.heat == pytest.approx((23639, 14072, 14072), abs=1)
    assert (s.cp, s.pellet_density, s.eps_p) == pytest.approx((1172, 1035, 0.33), rel=2e-3)
    assert (s.d_p, s.pore_radius, s.tortuosity, s.fixed_k) == (1.6e-3, 1.5e-7, 3, None)
    assert (b.length, b.diameter, b.eps_b, b.peclet, b.conduct) == (1.2, 0.5, 0.39, 2, 0.3)
    assert (b.wall_h, b.wall_T, b.ergun) == (0, 298.15, 1)
    assert (c.t_pr, c.t_ad, c.t_eq, c.P_feed) == (7, 33, 3, 6e5)
    assert (c.P_waste, c.P_ambient, c.T_feed) == (101325, 101325, 298.15)
    assert (c.product_flow, c.purity, c.feed_flow, c.C_backfill) == (1.9, None, None, 0)
    assert (c.tank, c.stages, c.efficiency, c.P_extra) == (2, 1, 0.65, 0.5e5)
    assert (c.leak_feed, c.leak_waste, c.leak_link, c.eq_at_feed_end) == (0, 0, 0, False)
    p = {k: v.default for k, v in inspect.signature(simulate).parameters.items()}
    assert (p["cells"], p["halves"], p["tol"], p["dt_max"]) == (20, 200, 3e-4, 0.1)
    assert (p["cold"], p["limited"], p["verbose"]) == (False, True, False)
    assert p["steer"] is None and (cycle.KI, cycle.KP) == (0.5, 6)


def test_template_is_the_own_case():
    a, b = my_case.mine, runs.own_case()
    for f in dataclasses.fields(Cycle):
        x, y = getattr(a, f.name), getattr(b, f.name)
        assert x == y or x == pytest.approx(y, rel=1e-6), f.name


def test_flow_conversion_and_ratios():
    assert report.normal_flow(1.0, 2 / math.sqrt(math.pi)) == pytest.approx(3600 / MOL_PER_NM3)
    for k in ("base", "own", "own 40 cells"):
        r = Z[k]
        assert 1 / r["air_ratio"] == pytest.approx(r["recovery"] * AIR[1] / r["purity"], rel=2e-3)


def test_choked_valve():
    area = math.pi / 4 * 0.5**2
    C = 5e-5
    flow = 0.685 * guide.throat(C, area) * 6e5 / math.sqrt(guide.M_AIR * R * 298.15)
    assert flow == pytest.approx(C * area * 6e5)
    # valve of Ch 6 (K_v 40, 6 bar): 43.7 mol/s at 300 K
    per = 6e5 / guide.flow_number(1.0, 1.0)
    assert 40 * per * math.sqrt(298.15 / 300) == pytest.approx(43.7, rel=0.005)


def test_limit_of_a_geometric_series():
    x = [5 - 2 * 0.8**n for n in range(3)]
    end, factor = guide.limit(*x)
    assert end == pytest.approx(5)
    assert factor == pytest.approx(0.8)


def test_grid_limit_of_a_power_law():
    v = [10 - 300 * n**-2.5 for n in (15, 30, 60)]
    p, end = guide.grid_limit(*v)
    assert p == pytest.approx(2.5)
    assert end == pytest.approx(10)


def test_heat_time_is_the_ratio_of_two_heats():
    s, b = Sorbent(), Bed()
    stored = (1 - b.eps_b) * s.pellet_density * 1.5 * s.cp
    carried = 2.64 / 2 * constant("heat_capacity_o2")
    assert guide.heat_time(2.64, 1.5) == pytest.approx(stored / carried)


def test_scaling_law_against_the_simulator():
    for L in (0.8, 1.2, 2.0, 2.5):
        r = Z["own 2.5 m" if L == 2.5 else f"L {L} grown"]
        assert r["nm3h"] == pytest.approx(Z["own"]["nm3h"] * L / 1.5, rel=0.015)


def test_starts_give_one_state():
    a = [Z[k]["nm3h"] for k in ("own", "cold leap", "stored plain")]
    assert max(a) / min(a) < 1.003
    assert not Z["cold plain"]["steady"]


def test_warnings_tell_an_input_from_a_result():
    r = simulate(Cycle(), cells=6, halves=2, leap=0)
    text = " ".join(report.warnings(r))
    assert "YOUR INPUT" in text and "NOT steady" in text
    assert abs(np.asarray(r.closure)).max() < 1e-9


def test_one_bed_against_the_balance():
    """Hand estimate of the first worked example."""
    s, b, L, P, j = Sorbent(cp=1e9), Bed(length=1.0), 1.0, 4e5, 15.0
    y = np.array(AIR)
    k = np.array(s.b0) * np.exp(np.array(s.heat) / (R * 298.15)) * y * P
    q = s.qmax * k[0] / (1 + k.sum())
    eps = b.eps_b + (1 - b.eps_b) * s.eps_p
    hand = L * (eps * y[0] * P / (R * 298.15) + (1 - b.eps_b) * s.pellet_density * q) / (y[0] * j)
    r = breakthrough(sorbent=s, bed=b, flow=j, P=P, t_end=200.0, cells=20)
    out = np.trapezoid(r.y_out[0], r.t) / y[0]
    assert hand == pytest.approx(96.4, abs=0.1)
    assert r.t[-1] - out == pytest.approx(hand, rel=0.02)


def test_forgotten_ambient_pressure_changes_only_the_energy():
    right = simulate(runs.own_case(), cells=6, halves=10)
    wrong = simulate(runs.own_case(P_ambient=101325.0), cells=6, halves=10)
    assert wrong.recovery == pytest.approx(right.recovery)
    assert wrong.energy < 0.98 * right.energy
    assert any("vacuum pump" in s for s in report.warnings(wrong))


def test_opening_velocity_and_chapter_6():
    """u = C P_F R T / P against the balance of weight and Ergun gradient."""
    u, ratio = guide.opening(6.25e-5, 5.5e5, 1.74e5)
    assert u == pytest.approx(6.25e-5 * 5.5e5 / (1.74e5 / (R * 298.15)))
    umf, e, d, rho = u / ratio, 0.39, 1.6e-3, 1.74e5 * 0.02896 / (R * 298.15)
    drag = 150 * 1.84e-5 * (1 - e)**2 / (e**3 * d**2) * umf + 1.75 * rho * (1 - e) / (e**3 * d) * umf**2
    assert drag == pytest.approx((1 - e) * (1035 - rho) * 9.80665, rel=5e-3)
    assert ratio == pytest.approx(1.25, abs=0.01)


def test_only_the_soft_valves_keep_the_bed_down():
    worst = {k: max(Z[k]["lift"].values()) for k in runs.LIFT}
    assert worst["lift one stage"] > 1 and worst["lift 2.5 m"] > 1.6
    assert worst["lift two stages"] > 0.7
    assert worst["lift gentle"] < 0.7 and worst["lift gentle 40"] < 0.7
    assert Z["lift one stage"]["nm3h"] == pytest.approx(Z["own"]["nm3h"], rel=1e-6)
    coarse = Z["lift gentle"]["nm3h"] / Z["own"]["nm3h"]
    fine = Z["lift gentle 40"]["nm3h"] / Z["own 40 cells"]["nm3h"]
    assert coarse == pytest.approx(0.948, abs=1e-3) and fine == pytest.approx(0.938, abs=1e-3)
    assert Z["lift gentle"]["steady"] and Z["lift gentle 40"]["steady"]
    assert 62.1 * (coarse - fine) == pytest.approx(0.6, abs=0.05)      # as printed in lesson h


def test_friction_is_the_cause_at_3_5_m():
    law = Z["own"]["nm3h"] * 3.5 / 1.5
    assert Z["L 3.5 grown"]["nm3h"] < 0.97 * law
    assert Z["L 3.5 grown, friction 5 %"]["nm3h"] == pytest.approx(law, rel=0.01)


def test_runs_of_the_experiment_are_steady():
    runs = [r for name, r in Z.items() if name.startswith("sun ")]
    assert len(runs) >= 11 and all(r["steady"] and r["stored"] < 5e-5 for r in runs)
    # the end does not depend on the way to it
    assert Z["sun 1.6"]["purity"] == pytest.approx(Z["sun 1.6 plain"]["purity"], abs=0.01)
    y = [Z[f"sun {q}"]["purity"] for q in (1.2, 1.5, 1.6)]
    assert 1.2 / np.interp(-92.6, [-v for v in y], (1.2, 1.5, 1.6)) == pytest.approx(0.770, abs=2e-3)

def test_two_stage_program_is_the_quoted_run():
    from app_b import two_stage
    cy, small, full_at = runs.LIFT["lift gentle"]
    assert two_stage.first / two_stage.soft.C_feed == pytest.approx(small)
    assert two_stage.full_at == full_at
    for f in dataclasses.fields(Cycle):
        x, y = getattr(two_stage.soft, f.name), getattr(cy, f.name)
        assert x == y or x == pytest.approx(y, rel=1e-6), f.name


def test_selectivity_of_lesson_g():
    s = Sorbent()
    alpha = s.b0[0] / s.b0[1] * math.exp((s.heat[0] - s.heat[1]) / (R * 296.15))
    assert alpha == pytest.approx(11.3, abs=0.05)
    assert runs.oxygen_b0(runs.RATIO) == pytest.approx(6.40e-9, rel=2e-3)
    assert runs.oxygen_b0(runs.RATIO) / s.b0[1] == pytest.approx(2.21, abs=0.01)
