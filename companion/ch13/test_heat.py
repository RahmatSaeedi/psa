"""Hand calculations and second routes. A test never writes a file the book prints."""
import math

import numpy as np

from ch13 import heat as h
from ch13 import swing_bed as b
from ch13 import water as w


def test_balance_by_hand():
    solid, ads, gas = h.bed_heat_capacity(1.9, 648800, 296.15)
    assert math.isclose(solid, 630 * 1172)                                  # 738 360
    assert math.isclose(ads, 630 * 1.9 * 29.1)
    assert math.isclose(gas, 0.6 * 263.5 * 29.1, rel_tol=1e-3)              # 4601
    # 1035 x 1172 x 0.00045^2 / (12 x 0.026) = 0.787 s
    assert math.isclose(h.lag(0.45e-3), 0.787, rel_tol=2e-3)


def test_thermal_wave_against_cells():
    """Second route: push warm gas through cells; the middle of the front must arrive on time."""
    n, dz, T = 400, 0.0025, np.zeros(400)
    solid, gas = 738e3, 4.6e3
    flux, dt = 36.5 * 29.1, 0.2
    steps = int(400 / dt)
    for _ in range(steps):
        T = T + dt * flux / dz * (np.concatenate([[1.0], T[:-1]]) - T) / (solid + gas)
    assert math.isclose(T.sum() * dz, h.thermal_speed(36.5 / 263.5, 263.5, solid + gas) * 400, rel_tol=2e-3)


def test_step_of_temperature_both_limits():
    """One slice adsorbs from a stream: heat stays (N2) or leaves with the gas (water)."""
    for heat, dq, dy in ((20000.0, 0.7, 0.78), (54000.0, 4.9, 1.343e-3)):
        gas = dq / dy + 0.6 * 263.5 / 630                                  # mol per kg solid
        step = heat * dq / abs(1172 - gas * 29.1)                          # heat spread over the solid between them
        assert math.isclose(h.temperature_step(heat, dq, dy, 263.5), step, rel_tol=1e-9)


def test_back_flow_by_hand():
    # feed 100 mol, 20.95 mol O2, recovery 0.5: 10.475 mol O2 in 11.263 mol of 93 % product
    assert math.isclose(h.back_flow_ratio(0.5, 0.93), (100 - 11.263) / 11.263, rel_tol=1e-3)


def test_cold_point_law_against_the_bed():
    """The bed program solves the balances cell by cell and does not know the law."""
    r, _ = b.steady(64)
    for i in (0, 1):
        ratio, P = r["bwd"][i] / r["net"][i, -1], r["net"][i, -1]
        law = h.forward_temperature(r["t_product"][i], ratio, r["T_f"][i] - r["T_b"][i])
        o = r["start"][i]
        assert np.abs(law - r["led"][i] / P - r["T_f"][i])[o:].max() < 0.1  # conduction closes the balance
        assert abs(r["net"][i, o] / P - 1) < 0.01                           # same moles everywhere
    m = np.abs(r["face"] - 0.15).argmin()                                   # flat part of the bed with a layer
    law = r["t_product"][1] - r["bwd"][1, m] / r["net"][1, -1] * (r["T_f"] - r["T_b"])[1, m]
    assert abs(law - r["T_f"][1, m]) < 0.3
    # with a wall the law must fail
    P, i = r["net"][3, -1], 3
    flow = b.CG * (r["fwd"][i] * r["T_f"][i] - r["bwd"][i] * r["T_b"][i])
    assert abs(flow[-1] - flow[r["start"][i]]) > 0.1 * P * b.CG * 30


def test_result_does_not_depend_on_the_cells():
    """Twice as many cells: the same beds. Each run starts from its own stored state."""
    (r, _), (f, _) = b.steady(64), b.steady(128)
    for i in range(4):
        a, c = b.facts(r, i), b.facts(f, i)
        assert abs(a["t_cold"] - c["t_cold"]) < 2.0 and abs(a["d_0"] - c["d_0"]) < 0.3
        assert abs(a["recovery"] - c["recovery"]) < 0.02 and abs(a["purity"] - c["purity"]) < 0.01


def test_result_does_not_depend_on_the_time_step():
    (r, _), h_ = b.steady(64), b.halved()
    for i in range(4):
        a, c = b.facts(r, i), b.facts(h_, i)
        assert abs(a["t_cold"] - c["t_cold"]) < 1.0
        assert abs(a["recovery"] - c["recovery"]) < 0.015 and abs(a["purity"] - c["purity"]) < 0.01


def test_lifting_velocity_is_that_of_chapter_6():
    from ch06 import gasflow as g
    for d in (b.PELLET, b.COARSE):
        for p, T in ((b.P_LOW, 296.15), (b.P_MID, 250.0), (b.P_HIGH, 296.15)):
            assert math.isclose(b.lift_velocity(p, T, d), g.lift_velocity(p, T, d), rel_tol=1e-9)


def test_short_steps_lift_the_bed_and_slow_ones_do_not():
    old = np.load(b.STORE)
    r = b.run([0.0, 0.15], state=[old[f"bed64_{j}"][:2] for j in range(6)], cycles=1, pellets=(b.PELLET, b.COARSE))
    fine, coarse = r["lift"][b.PELLET], r["lift"][b.COARSE]
    assert fine[1].min() > 5 and fine[3].min() > 5 and fine[2].min() > 0.9    # even the 24 s step
    assert coarse[1].min() > 1 and coarse[3].min() > 1 and coarse[2].max() < 0.7
    # by hand: velocity of the feed step at 23 C over the lifting velocity of chapter 6
    assert math.isclose(17 * 8.314 * 296.15 / 648800 / b.lift_velocity(648800, 296.15, 0.45e-3), 1.08, abs_tol=0.01)
    s = b.slow()
    assert s["history"][-1].max() < 1e-3
    assert s["lift"][b.COARSE].max() < 0.7
    # the claim of the lesson: the cold part keeps its temperature, the product end does not
    x, y = b.facts(r, 1), b.facts(s, 1)
    assert abs(x["t_cold"] - y["t_cold"]) < 1.5 and abs(x["t_f"] - y["t_f"]) < 1.0
    assert y["hot_product"] - x["hot_product"] > 5
    law = h.forward_temperature(s["t_product"], s["bwd"][:, -20] / s["net"][:, -1], (s["T_f"] - s["T_b"])[:, -20])
    assert np.abs(law - s["led"][:, -20] / s["net"][:, -1] - s["T_f"][:, -20]).max() < 0.1


def test_second_order_part_of_the_faces():
    """Nothing at a step, half a step on a straight line."""
    T = np.full((1, 80), 296.15)
    T[0, :20] += 10.0
    up, down = b.face_bend(T, np.array([296.15]), np.array([0]), np.ones((1, 79), bool))
    assert np.allclose(up, 0) and np.allclose(down, 0)                       # a step gets no overshoot
    T = 296.15 + 0.1 * np.arange(80.0)[None, :]
    up, _ = b.face_bend(T, np.array([304.15]), np.array([0]), np.ones((1, 79), bool))
    assert np.allclose(up[0, 2:-1], 0.05)                                    # a straight line: half a step


def test_wall_decay_by_steps():
    """d(theta)/dz = -(4 U t/D)/(P c) theta, stepped along the bed."""
    th, dz = 1.0, 1e-5
    for _ in range(int(0.29 / dz)):
        th -= dz * th * 4 * 5 * 60 / (0.2 * 60 * 29.1)
    assert math.isclose(th, math.exp(-0.29 * h.wall_decay(5, 0.2, 60, 60)), rel_tol=1e-3)


def test_isotherms_by_hand():
    # 5A at 25 C: e^(9955/298.15) = 3.1716e14, a = 3.508e6, b = 1.495e5, t = 0.18327
    e = math.exp(9955 / 298.15)
    a, bb, t = 1.106e-8 * e, 4.714e-10 * e, 0.3548 - 51.14 / 298.15
    q = w.zeolite(0.872, 298.15)
    assert math.isclose((q / (a * 0.872))**(-t) - 1, (bb * 0.872)**t, rel_tol=1e-9)
    # F-200 at 60 % humidity: about 9 mol/kg in Fig. 2 of the paper, 21 % by mass in another
    assert 8 < w.alumina(0.6, 298.15) < 11.7
    assert math.isclose(w.p_sat(w.pressure_at(5.0, 298.15, w.alumina_at) * 0 + 25), 3.162, rel_tol=1e-3)
    assert math.isclose(w.alumina_at(w.pressure_at(5.0, 298.15, w.alumina_at), 298.15), 5.0, rel_tol=1e-9)


def test_theta_by_hand():
    # 54000/8.314 x (1/286.15 - 1/296.15) = 0.7664
    assert math.isclose(w.theta(54000, 286.15, 296.15), math.exp(0.7664), rel_tol=1e-3)


def layer(pressure, k, th, ratio, dz, n, cycles, uh=0.1385, th_time=24, tl_time=30, rho=870.0, m=12):
    """Second route: a layer that starts dry, fed with water and purged with dry gas.
    Returns the water pressure in equilibrium with every cell, Pa."""
    ul = uh * th_time / (tl_time * ratio)
    q, RT = np.zeros(n), 8.314 * 296
    for _ in range(cycles):
        for u, t, f, p0, order in ((uh, th_time, th, 872.0, range(n)),
                                   (ul, tl_time, 1.0, 0.0, range(n - 1, -1, -1))):
            fade = math.exp(-k * dz / u)
            for _ in range(m):
                pe, p, gain = f * pressure(q), p0, np.empty(n)
                for i in order:                                  # exact in a cell of constant pe
                    out = pe[i] + (p - pe[i]) * fade
                    gain[i], p = (p - out) * u / dz, out
                q = np.maximum(q + t / m * gain / RT / rho, 0)
    return pressure(q)


def test_guard_layer_against_cycles():
    """Slope of the profile, for a straight and a curved isotherm, with and without theta."""
    for f, th in ((lambda q: q * 872 / 2, 1.0), (lambda q: q * 872 / 2, 1.3), (lambda q: 872 * (q / 2)**2, 1.3)):
        ell = w.decay_length(50, 0.1385, 24, 30, 0.2932, th)
        pe, x = layer(f, 50, th, 0.2932, ell / 8, 40, 400), (np.arange(40) + 0.5) / 8
        use = (x > 0.5) & (x < 2.5)
        assert math.isclose(-np.polyfit(x[use], np.log(pe[use]), 1)[0], 1.0, rel_tol=0.03)


def test_guard_layer_fails_when_condition_fails():
    """theta VH/VL = 0.38 holds the water back; 1.17 lets it through."""
    good, bad = (layer(lambda q: q * 872 / 1.2, 50, 1.3, v, 0.00125, 40, 300)[-1] for v in (0.2932, 0.9))
    assert good < 0.01 * 872 and bad > 20 * good


def test_project_layer_by_hand():
    """Hand route with rounded numbers: 345.2 Nm3/h in two beds, 86 s, 0.2827 m2; 44.615 mol in one Nm3."""
    d = lambda key: w.read("design", key)  # noqa: E731
    feed = d("feed_flow") / 3600 * d("cycle_time") / 2 / d("bed_area") * 44.615
    back = d("balance_waste_flow") / d("feed_flow") * feed
    u = 1.114 * feed * 8.314 * 298.15 / (1e5 * d("cycle_pressure_high")) / 39
    ratio = 1.436 * feed / back * d("cycle_pressure_low") / d("cycle_pressure_high")
    thick = 7.15 * w.decay_length(30, u, 39, 39, ratio, 1.403)
    assert math.isclose(thick, w.read("ch13", "project_guard_thickness"), rel_tol=5e-3)
    assert thick < d("bed_guard_height")


def test_recovery_is_read_from_the_right_column():
    (_, cold, mark), (_, warm, none) = w.simulated_recovery(5), w.simulated_recovery(25)
    assert mark and not none and 0.3 < cold / 100 < warm / 100 < 0.7
