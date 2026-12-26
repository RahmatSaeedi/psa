"""Tests of hospital.py; expected values by hand or by a second route."""
import math

import pytest

from bookdata import problems
from ch30 import ch30_pipeline as pipe
from design import hospital as h
from design import demand, outdoor, process


def test_flows_by_hand():
    # 1.02^10 = 1.2190; first year 976.6 (chapter 30) -> 1190.5 L/min
    assert h.flows("first")[0] == pytest.approx(976.6, abs=0.1)
    assert h.flows("design")[0] == pytest.approx(1190.5, abs=0.3)
    # outbreak: 40 x 0.75 x 10 / 0.95 = 315.8 more, theatres 114.6 -> 50
    main, branch = h.flows("outbreak")
    assert main == pytest.approx(1190.5 + 315.8 - 64.6, abs=0.5)
    assert branch["wards"] == pytest.approx(1.2190 * 114.8 + 315.8, abs=0.3)


def test_allowed_gradient_and_tube():
    assert h.gradient() == pytest.approx(20000 / 295)
    need, size = h.tube(976.6)             # chapter 30: 29.81 mm -> 35
    assert need * 1000 == pytest.approx(29.81, abs=0.01)
    assert size == 35
    assert h.tube(10)[1] == 22             # never below the least tube


def test_mains_are_large_enough_for_the_design_year():
    main, q = h.flows("design")
    critical = q["high dependency"] + q["intensive care"]
    third = h.GROWTH * pipe.section_flows()["M3"]
    for flow, (_, _, size) in zip((main, third, third, critical), h.MAIN):
        assert pipe.BORE[size] >= h.tube(flow)[0]
    assert pipe.BORE[42] >= h.tube(h.SUPPLY_EXTRA * main)[0]


def test_one_pipe_by_hand():
    # 30 m of 22 mm, 100 L/min; Blasius f = 0.316 Re^-0.25 is close
    q, d, p1 = 100 / 60000, 0.0202, 4.2e5 + pipe.PATM
    re = 4 * pipe.RHO_B * q / (math.pi * d * pipe.MU)
    v = 4 * q / (math.pi * d**2) * 101325 / p1
    rho = pipe.RHO_B * p1 / 101325
    hand = 0.316 * re**-0.25 * 1.3 * 30 / d * rho * v**2 / 2
    assert 4.2e5 - h.after(4.2e5, 30, 22, 100) == pytest.approx(hand, rel=.04)


def test_closed_ring_section_gives_the_single_line():
    # M5 shut: the ring is chapter 30's line; add the pieces one by one
    main, q = h.flows("first")
    p = h.after(4.2e5, 120, 42, main)
    critical = q["high dependency"] + q["intensive care"]
    rest = q["family"] + q["wards"] + critical
    for length, flow in ((45, rest), (45, rest - q["family"]),
                         (60, critical)):
        p = h.after(p, length, 35, flow)
    size = h.branch_sizes()["intensive care"]
    p = h.after(h.after(p, 25, size, 600), 5, 15, 60)
    assert h.network("first", 3)["intensive care"] == pytest.approx(p / 1e5)


def test_loss_keeps_the_rule_in_every_case():
    values = [h.loss(c)[0] for c in ("first", "design", "outbreak")]
    assert values == sorted(values) and values[-1] <= pipe.LOSS / 1e5
    for case in ("first", "design", "outbreak"):
        assert h.loss(case, False)[0] < h.loss(case)[0]


def test_changeover_window():
    # 3.7 + 0.08 + 0.05 + 0.10 = 3.93; 4.2 - 0.1 - 0.1 = 4.0 (chapter 30)
    assert h.window(0.08) == pytest.approx((3.93, 4.0))
    low, high = h.window(h.loss("design")[0])
    assert low <= h.SET_2 <= high
    assert h.outlet(h.SET_2, h.loss("design")[0]) >= pipe.P_MIN / 1e5


def test_outlet_and_tank_pressure_by_hand():
    assert h.outlet(3.98, 0.10) == pytest.approx(3.73)
    atm = outdoor.conditions("herat")["pressure_standard"] / 100
    assert atm == pytest.approx(pipe.PATM / 1e5, abs=1e-4)
    assert h.tank() == pytest.approx(0.901 + 4.2 + 0.3, abs=1e-3)


def test_cylinder_against_the_ideal_gas_and_the_library():
    # NIST at 20 C: 6569 mol/m3 at 150 bar, 580 at 14 bar
    assert h.cylinder() == pytest.approx(0.05 * (6569 - 580) * 0.022414,
                                         rel=2e-3)
    ideal = 0.05 * 136e5 / (8.314462618 * 293.15) * 0.022414
    assert ideal < h.cylinder() < 1.1 * ideal
    assert h.cylinder(-15) < h.cylinder()


def test_manifold_by_hand():
    m = h.manifold()
    assert m["count"] == math.ceil(720 / 6.712) == 108
    # outbreak 58.45 Nm3/h x 4 h = 233.8 Nm3 = 3.48 banks -> 4
    assert m["banks"] == 4
    assert m["line_out"] == pytest.approx(268.5 / 58.45, rel=1e-3)
    assert m["line_out"] >= h.CONNECTED_HOURS
    assert m["total_out"] == pytest.approx(724.9 / 58.45, rel=1e-3)
    assert m["total"] >= process.BACKUP_VOLUME


def test_records_are_complete_and_new():
    new = h.records()
    assert not [k for k, r in new.items() if problems(r)]
    for module in (demand, outdoor, process):
        assert not set(new) & set(module.records())
