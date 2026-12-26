"""Tests of vessel.py; expected values by hand."""
import math

import pytest

from bookdata import problems
from ch31 import vessel31
from design import equipment, process, publish, vessel as a


def test_wall_by_hand():
    # SE = 117.3; 301/(117.3 - 0.6) = 2.579; 602/(234.6 - 0.2) = 2.568
    w = a.wall()
    assert w["shell"] == pytest.approx(2.579, abs=1e-3)
    assert w["head"] == pytest.approx(2.568, abs=1e-3)
    # 117.3 x 7/(301 + 4.2) = 2.690 MPa
    assert w["mawp_shell"] == pytest.approx(26.90, abs=0.01)
    assert w["shell"] + a.CA < a.WALL


def test_hydrotest_by_hand():
    # 14.3 bar; column 2.1 m of water 0.206 bar; 1.4506 x 608/16 = 55.1
    h = a.hydrotest()
    assert h["pressure"] == pytest.approx(14.3)
    assert h["stress"] == pytest.approx(55.1, abs=0.1)
    assert h["pressure"] > h["american"]


def test_crown_opening_by_hand():
    # t_r = 602/(276 - 0.2) = 2.183; d = 114.3 - 2 x 7.56 = 99.18
    r = a.openings()["crown"]
    assert r["t_r"] == pytest.approx(2.183, abs=1e-3)
    assert r["d"] == pytest.approx(99.18)
    assert r["need"] == pytest.approx(
        99.18 * 2.183 + 2 * 7.56 * 2.183 * (1 - 118 / 138), rel=1e-3)
    assert min(x["ratio"] for x in a.openings().values()) > 1


def test_crown_radius_of_the_head_is_the_diameter():
    assert vessel31.ellipse_radii(0, a.D / 2, a.D / 4)[1] == \
        pytest.approx(a.D)


def test_hoop_range_and_crown_life_by_hand():
    # 0.4886 x 609/14 = 21.25; crown 42.5: 5e6 (49.12/42.51)^5 = 10.3e6
    assert a.mean_range(8) == pytest.approx(21.25, abs=0.02)
    _, rng, years = a.fatigue()["crown nozzles N1 N2"]
    assert rng == pytest.approx(42.5, abs=0.05)
    assert years == pytest.approx(28.05, abs=0.1)     # chapter 31


def test_every_weld_lasts_longer_than_the_plant():
    for dp in (None, a.pressure_range_herat()):
        lives = {k: x[2] for k, x in a.fatigue(dp).items()}
        assert min(lives.values()) > a.YEARS
        assert min(lives, key=lives.get) == "crown nozzles N1 N2"


def test_closing_seam_by_hand():
    # K = 1.085 + 0.5 x 3/7 = 1.300; 1.300 x 21.25 = 27.6 MPa. Class 71:
    # knee 0.737 x 71/1.35 = 38.76; 5e6 (38.76/27.6)^5 = 2.73e7 cycles
    # = 74.5 years, a little less with the rare loads
    k, rng, years = a.fatigue()["closing seam C2 (class 71)"]
    assert k == pytest.approx(1.300, abs=1e-3)
    hand = 5e6 * (0.737 * 71 / 1.35 / rng)**5 / a.cycles_per_year()
    assert hand == pytest.approx(74.5, abs=0.6)
    assert 0.97 * hand < years < hand
    # same stress, welded from both sides
    assert a.fatigue()["girth seams"][1] == pytest.approx(rng)


def test_crown_life_in_herat_by_hand():
    # 6.000 - 0.901 = 5.099 bar; 28.05 (4.886/5.099)^5 = 22.7 years
    dp = a.pressure_range_herat()
    assert 10 * dp == pytest.approx(5.099, abs=1e-3)
    years = a.fatigue(dp)["crown nozzles N1 N2"][2]
    assert years == pytest.approx(28.05 * (4.886 / 5.099)**5, abs=0.1)
    # the simulated range in Herat is smaller, so this is a lower bound
    r = process.simulated("the last in Herat")
    assert r["high"] - r["low"] < dp * 1e6


def test_offset_factor():
    assert a.offset_factor(1, 8) == pytest.approx(1 + 3 / 8)
    assert a.offset_factor(1, 8, 12) < a.offset_factor(1, 8)


def test_filling_takes_the_volume_of_the_vessel():
    v = process.volumes()
    total = (v["zeolite"] + v["guard"] + v["area"] * process.BALLS
             + 2 * v["head"])
    assert sum(x[1] for x in a.fill()) == pytest.approx(total)
    zeolite = next(kg for n, _, kg in a.fill() if n == "zeolite")
    assert zeolite == pytest.approx(process.bed()["mass"])


def test_support_load_by_hand():
    # 36.9 + 214.2 + 59.4 + 39.6 = 350.1 kg on 0.28274 m2: 12.14 kPa
    q = a.support_load()
    assert q["weight"] == pytest.approx(0.01214, rel=2e-3)
    assert q["load"] == pytest.approx(0.03214, rel=2e-3)
    assert max(q["blowdown"], q["equalise"]) < a.DP_DESIGN


def test_screens_hold_the_beads():
    st = a.strainer()
    assert st["holds_low"] < a.ALUMINA_BEAD
    assert st["holds_top"] < a.BEAD_MIN and a.MESH < a.BEAD_MIN
    assert a.STRAINER_OD < a.N_OD - 2 * a.N_WALL        # passes the nozzle
    assert st["ratio"] > 1
    # N2: 0.2594 x 4 x 88.9 x 80/82.9^2 = 1.07, the closed end not counted
    assert st["ratio_top"] == pytest.approx(
        0.463 * 0.56 * 4 * 88.9 * 80 / 82.9**2, rel=3e-3)
    assert st["ratio_top"] >= 1


def test_upper_head_can_be_filled():
    # x = 70/150: 0.0424115 (2/3 - 0.46667 + 0.03388) = 9.92 L; 13.9 kg
    p = a.poured()
    assert p["free"] == pytest.approx(0.00992, abs=1e-5)
    assert p["balls"] == pytest.approx(138.5 - 13.9, abs=0.1)
    # balls poured through N2 lie in a cone of 25 to 29 degrees from the edge
    # of the nozzle: enough of them to rake level at the strainer
    r = [0.3 * (i + 0.5) / 3000 for i in range(3000)]
    void = sum(2 * math.pi * x * 1e-4 * max(
        0.0, 0.15 * math.sqrt(1 - (x / 0.3)**2) - 0.15
        + max(0.0, x - 0.0486) * math.tan(math.radians(25))) for x in r)
    assert void < p["free"]
    # a jet from holes in the end plate would stir them: 33.2/1.07 = 31 m/s,
    # 1.22 x 31^2/2 = 580 Pa against 2/3 d rho g = 92 Pa of one ball
    v = a.nozzle_velocity()["equalise"] / a.strainer()["ratio_top"]
    assert 1.22 * v**2 / 2 > 5 * (2 / 3 * 0.006 * 1400 / 0.6 * 9.81)


def test_head_area_by_integration():
    r, b, n = 304.0, 152.0, 20000
    ring = 0.0
    for i in range(n):
        t = (i + 0.5) / n * math.pi / 2
        ring += (2 * math.pi * r * math.sin(t) * math.pi / 2 / n
                 * math.hypot(r * math.cos(t), b * math.sin(t)))
    assert a.head_area(608) == pytest.approx(ring, rel=1e-5)


def test_blank_and_shell_mass_by_hand():
    assert a.shell_blank() == pytest.approx(1910.09, abs=0.01)
    # 1910.09 x 8 x 1420 mm3 x 7850 kg/m3 = 170.3 kg
    assert a.bill()[0][2] == pytest.approx(170.3, abs=0.1)


def test_bolts_balance_the_moment():
    # sum of F_i x_i with a linear pull: M = n F d_b/4
    f, n, d = 1000.0, a.BOLTS, a.BOLT_CIRCLE
    moment = sum(f * math.cos(2 * math.pi * i / n)**2 * d / 2
                 for i in range(n))
    k = a.skirt()
    assert 4 * moment / (n * d) == pytest.approx(f)
    assert k["pull"] == pytest.approx(
        4 * k["M"] / (n * d) - k["W"] / n)
    assert a.skirt(a.QUAKE_HERAT)["bolt"] < 160        # MPa


def test_grooves_by_hand():
    # 16 + 36 x 0.57735 = 36.78; 24 + 32 + 32 = 88
    assert a.v_groove(8) == pytest.approx(36.78, abs=0.01)
    assert a.bevel_groove(8) == pytest.approx(88)


def test_parts_fit_together():
    half = a.INSERT_SIZE / 2
    assert a.Z_PORT - half > a.FLANGE_EDGE + 5 * a.WALL       # C1 is clear
    # the metal that replaces the opening stays inside the insert
    assert half > a.openings()["port"]["d"]
    # the skirt stands clear of the girth seam and of the feed flange
    assert a.Z_SKIRT < 0 < a.FLANGE_EDGE
    assert a.Z_N1 - a.Z_BASE > 400


def test_records_are_complete_and_merge():
    r = a.records()
    assert not any(problems(x) for x in r.values())
    publish.merge({"process": process.records(), "vessel": r})
    assert len({(p, n) for p, n, _, _ in a.dimensions()}) == \
        len(a.dimensions())


def test_design_temperature_covers_the_hot_day():
    # 42 + 10 - 8.75 = 43.25 C to the beds; table: 35 C -> 69, 45 C -> 80
    hot = a.hot_bed()
    assert hot["feed"] == pytest.approx(43.25)
    assert hot["bed"] == pytest.approx(69 + 11 * 8.25 / 10)
    assert a.T_HOT > hot["bed"] + 10


def test_blowdown_uses_the_chosen_waste_path():
    # choked flow is proportional to Kv: the simulator has C_waste R T =
    # 1.2e-4 x 8.314 x 298.15 = 0.2975 m/s with Kv 18.6; chosen: 40.4;
    # 0.2975 x 40.4/18.6 = 0.646; in the tube x (600/82.9)^2 = 33.9
    simple = (process.BASE.C_waste * process.R * process.BASE.T_feed
              * equipment.waste_path()
              / equipment.kv_of(process.BASE.C_waste))
    assert a.waste_velocity() == pytest.approx(simple, rel=0.01)
    assert a.nozzle_velocity()["blowdown"] == pytest.approx(33.9, abs=0.2)


def test_flange_and_strainer_pass_the_opening_of_the_skirt():
    # the flange DN 100 has 220 mm; the strainer is 280 mm long and hangs
    # 300 mm below the tangent line, 434 mm above the top of the base ring
    assert a.FLANGE[a.N_DN][0] + 50 < a.SKIRT_HOLE
    long = -a.D / 4 - a.Z_N1 + a.STRAINER_IN
    assert long == pytest.approx(280)
    assert a.Z_N1 - a.Z_BASE - a.BASE_T > long
    # the opening stays between the flange and the base ring
    assert a.Z_HOLE + a.SKIRT_HOLE / 2 < a.Z_SKIRT
    assert a.Z_HOLE - a.SKIRT_HOLE / 2 > a.Z_BASE + a.BASE_T


def test_skirt_stress_by_hand():
    # W/(pi 610 6) = 0.649; 4 M/(pi 610^2 6) = 2.281; f = asin(300/610)
    # = 0.5142, left 1 - (0.5142 + 0.4918 x 0.8707)/pi = 0.700
    assert a.skirt()["press"] == pytest.approx(0.649 + 2.281 / 0.700,
                                               abs=0.01)
