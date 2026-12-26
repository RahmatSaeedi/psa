"""Second routes, hand values and maker's tables for chapter 24."""
import math
import os

from bookdata import ROOT
from ch24 import air24 as a
from ch24 import line24 as c

BAR = 1e5


def test_intake_by_partial_pressures():
    """Second route: mole fraction of dry air times the ideal-gas volume."""
    P1, t1, pw = c.site(c.H)
    v = a.intake(400, P1, t1, pw) / 3600                     # m3/s
    dry = P1 * v / (a.R * (t1 + a.T0)) * (1 - pw / P1)
    assert math.isclose(dry * 3600 / a.MOL_NM3, 400, rel_tol=1e-9)
    assert a.intake(100, a.P0, 0, 0) == 100


def test_plate_undoes_every_loss():
    P1, t1, pw = c.site(c.H)
    v = a.plate(400, P1, t1, pw, 1500, 0.03, 0.05)
    dry = (P1 - 1500) * (1 - pw / P1) * v / (a.R * (t1 + a.T0)) / a.MOL_NM3
    assert math.isclose(dry * 0.95 * 0.97, 400, rel_tol=1e-9)


def test_recirculation_by_repeated_cycles():
    """Second route: send the waste back round after round until nothing changes."""
    x, y0, psi, F = 0.1, 0.2095, 0.40, 11.0
    y = y0
    for _ in range(200):
        waste = y * (1 - psi) / (1 - 1 / F)                  # O2 left / gas left
        y = (1 - x) * y0 + x * waste
    assert math.isclose(y, a.recirculated(x, y0, psi, F), rel_tol=1e-12)
    assert a.recirculated(0, y0, psi, F) == y0


def test_load_unload_by_a_clock():
    on, off, full = 40.0, 60.0, 50.0
    energy = on * full + off * 0.25 * full
    assert math.isclose(energy / 100 / full, a.load_unload(0.4, 0.25))


def test_straight_line():
    b0, b1 = a.straight([(0, 1), (1, 3), (2, 5)])
    assert math.isclose(b0, 1) and math.isclose(b1, 2)


def test_receiver_by_time_steps():
    """Second route: follow the pressure with small steps through one cycle."""
    V, dP, T, n_c, n = 2.0, 5e4, 325.0, 5.0, 3.0
    p, t, dt, loaded = 0.0, 0.0, 1e-3, True
    while True:
        p += ((n_c if loaded else 0) - n) * a.R * T / V * dt
        t += dt
        if loaded and p >= dP:
            loaded = False
        elif not loaded and p <= 0:
            break
    assert math.isclose(t, sum(a.cycle_times(V, dP, T, n_c, n)), rel_tol=1e-3)


def test_smallest_receiver_is_enough_for_every_use():
    V = a.smallest_receiver(5.0, 313, 5e4, 60)
    times = [sum(a.cycle_times(V, 5e4, 313, 5.0, 5.0 * k / 200)) for k in range(1, 200)]
    assert math.isclose(min(times), 60, rel_tol=1e-9)
    assert times.index(min(times)) == 99                     # at half load


def test_pulse_receiver_by_hand():
    # 10 s at twice the mean, 10 s at nothing: 10 s of the mean is stored
    V, mean, path = a.pulse_receiver([0, 10, 20], [2, 0], 300, 1e5)
    assert mean == 1 and math.isclose(V, 10 * a.R * 300 / 1e5) and abs(path[-1]) < 1e-12


def test_settling_and_drain_by_hand():
    u = a.settling(1e-5, 9.81, 325.15)
    assert math.isclose(u, 1000 * 1e-10 * 9.81 / (18 * 1.963e-5), rel_tol=1e-3)
    # isentropic flow to the throat: rho* a* with T* = T 2/2.4, P* = P (2/2.4)^3.5
    T, P, M = 325.15, 8.4e5, 0.0289652
    Ts, Ps = T / 1.2, P / 1.2**3.5
    n = Ps / (a.R * Ts) * math.sqrt(1.4 * a.R * Ts / M) * math.pi / 4 * 0.004**2
    assert math.isclose(n, a.drain_flow(0.004, P, T), rel_tol=2e-3)


def test_dryer_model_against_the_maker():
    """The table of the maker was not used to fit; only its rated point was."""
    app = a.approach_from_plate(486, 4110, 930)[2]
    assert 10 < app < 11
    for p, f in zip(c.P_IN, c.F_P):
        assert abs(a.dryer_factor(35, (p + 1) * BAR, app) - f) < 0.02
    for t, f in zip(c.T_IN, c.F_IN):
        m1, m2 = a.dryer_factor(t, 8e5, app), a.dryer_factor(t, 8e5, app, share=True)
        assert min(m1, m2) * 0.95 < f < max(m1, m2) * 1.02 or t == 30


def test_dryer_heat_by_enthalpies():
    """Second route: enthalpy of vapour and liquid counted from liquid water at 0 C."""
    P, w1, w2 = 8e5, a.omega(a.psat(35), 8e5), a.omega(a.psat(3), 8e5)
    hv = lambda t: a.t5.latent_ref(273.15) + a.CPW * t       # noqa: E731
    before = a.CP * 35 + w1 * hv(35)
    after = a.CP * 25 + w2 * hv(25) + (w1 - w2) * 75.3 * 19
    assert math.isclose(before - after, a.dryer_heat(35, w1, 3, P, 10), rel_tol=0.01)


def test_overloaded_dryer_closes_its_balance():
    t = a.overloaded(500, 52, 0.0144, 8.4e5, 0.3)
    assert math.isclose(a.dryer_heat(52, 0.0144, t, 8.4e5, 0.3 * (52 - t)), 500, rel_tol=1e-6)


def test_overloaded_dryer_keeps_half_of_the_vapour():
    """Hand balance of lesson e: 479 J/mol = air 155 + water 324, dew point near 36 C."""
    P1, _, pw = c.site(c.H)
    w1 = a.omega(pw, P1)
    w3 = a.omega(a.psat(35.6), P1 + 7.5e5)
    assert math.isclose(29.10 * 10.41 * (52 - 35.6) / 32 + (w1 - w3) * 43500, 479, rel_tol=0.01)
    assert 0.45 < w3 / w1 < 0.5


def test_drop_with_larger_drag():
    """Second route: put the drop back into the balance of the two forces."""
    u, acc, T, rho = 0.64, 4500.0, 325.15, 9.0
    d, re = a.smallest_drop(u, acc, T, rho, corrected=True)
    drag = 3 * math.pi * a.viscosity(T) * d * u * (1 + 0.15 * re**0.687)
    assert math.isclose(drag, math.pi / 6 * d**3 * 1000 * acc, rel_tol=1e-6)
    assert a.smallest_drop(u, acc, T, rho)[0] < d


def test_best_age_of_a_filter():
    """The rule of lesson i against a search: mean cost C/t + k t/2 is least when k t^2/2 = C."""
    cost, k = 150.0, 0.03
    best = min(range(1, 1000), key=lambda t: cost / t + k * t / 2)
    assert math.isclose(k * best**2 / 2, cost, rel_tol=0.01)


def test_most_penetrating_size_and_layers():
    d_f, ch, U, T, P = 0.5e-6, 0.06, 0.1, 303.15, 8e5
    pen = {d: a.penetration(sum(a.fibre(d, d_f, ch, U, T, P)), d_f, ch, 3e-4)
           for d in (1e-8, 3e-8, 1e-7, 3e-7, 1e-6)}
    assert max(pen, key=pen.get) == 1e-7
    # second route: many thin layers after each other
    e, L, N = 0.17, 3e-4, 200000
    left = 1.0
    for _ in range(N):
        left *= 1 - 4 * ch * e * (L / N) / (math.pi * d_f * (1 - ch))
    assert math.isclose(left, a.penetration(e, d_f, ch, L), rel_tol=1e-3)


def test_slip_for_large_and_small_drops():
    assert a.slip(1e-5, 288.15, 101325) < 1.03
    # free path 0.0663 um at the sea: Kn = 1.326 at 0.1 um; hand value 2.89
    assert math.isclose(a.slip(1e-7, 288.15, 101325), 2.89, abs_tol=0.02)


def test_oil_vapour():
    h = a.heat_from_ratio(20, 40, 20)
    assert math.isclose(a.vapour_ratio(40, 20, h), 20, rel_tol=1e-9)
    # second route: d ln p / dT = h / (R T^2) in small steps
    s, T = 0.0, 293.15
    for _ in range(20000):
        s += h / (a.R * (T + 0.0005) ** 2) * 0.001
        T += 0.001
    assert math.isclose(math.exp(s), 20, rel_tol=1e-4)
    # the heat found from the maker's factor lies between eicosane and octacosane
    assert 102e3 < h < 142e3


def test_pressure_price_is_the_slope_of_the_work():
    P1, P2 = 90093.0, 8.4e5
    w = lambda p: a.t5.stage_work(315.15, p / P1)            # noqa: E731
    slope = (w(P2 + 10) - w(P2 - 10)) / 20 / w(P2)
    assert math.isclose(slope, a.pressure_price(P1, P2), rel_tol=1e-6)
    i = lambda p: math.log(p / P1)                           # noqa: E731
    assert math.isclose((i(P2 + 10) - i(P2 - 10)) / 20 / i(P2), a.isothermal_price(P1, P2), rel_tol=1e-6)


def test_feed_profile_has_mean_one():
    path = os.path.join(ROOT, "diagrams", "data", "ch24-feed.csv")
    rows = [list(map(float, s.split(","))) for s in open(path, encoding="utf-8").read().split()[1:]]
    mean = sum(r[1] * 0.5 for r in rows[:-1]) / rows[-1][0]
    assert math.isclose(mean, 1, abs_tol=1e-3) and abs(rows[-1][2]) < 1e-3


def test_puzzle_numbers():
    text = open(os.path.join(ROOT, "companion", "ch24", "expected", "e_dryer.txt"), encoding="utf-8").read()
    for part in ("189.5", "1115", "498"):
        assert part in text


def test_project_table_of_lesson_i():
    """The table of the project line repeats the published numbers of companion/design."""
    from bookdata import read
    printed = {"compressor_suction_needed": 501, "compressor_suction_flow": 510, "compressor_discharge_gauge": 6.2,
               "compressor_rated_gauge": 7.5, "compressor_power_duty": 45.3, "compressor_motor_power": 55,
               "dryer_plate_needed": 1110, "dryer_plate": 1200, "air_receiver_volume_needed": 5.23,
               "air_receiver_volume": 6, "filter_oil_before": 10.17, "filter_oil_after": 0.034,
               "dryer_factor": 0.349, "compressor_vsd_saving": 2.45, "dryer_flow": 387,
               "compressor_package_efficiency": 0.736, "compressor_pressure_ratio": 8.01, "air_receiver_feed_peak": 2.03, "feed_flow": 345.2,
               "dryer_plate_full_flow": 1189, "dryer_plate_room_air": 1280, "bed_air_temperature_hot": 43.25,
               "dryer_inlet_temperature": 52, "compressor_idle_share": 0.265}
    for key, value in printed.items():
        assert math.isclose(read("design", key), value, rel_tol=1e-9), key


def test_dryer_of_the_project_needs_outdoor_air():
    """The condition of lesson i: the chosen plate is enough with outdoor air, too small with room air."""
    from bookdata import read
    plate = read("design", "dryer_plate")
    assert read("design", "dryer_plate_full_flow") < plate < read("design", "dryer_plate_room_air")
    # hand reading of the table of the maker: inlet 54 C, room 44 C, 5.8 bar gauge
    factor = (0.55 - 0.10 * 4 / 5) * (0.79 - 0.11 * 4 / 5) * (0.86 + 0.07 * 0.8)
    assert math.isclose(read("design", "dryer_flow") / factor, read("design", "dryer_plate_room_air"), rel_tol=2e-3)
    assert round(100 * plate * factor / read("design", "dryer_flow")) == 94


def test_receiver_and_load_of_the_project_by_hand():
    """Lesson i: the printed pulse gives the published receiver; the printed volumes give x."""
    from bookdata import read
    v = 8.314 * 316.4 * (1.549 - 1) * 25.4 * 4.278 / 0.3e5
    assert math.isclose(v, read("design", "air_receiver_volume_needed"), rel_tol=5e-3)
    v1 = 345.2 * 101.325 / (90.093 - 1.5) * 289.36 / 273.15 / 0.97          # m3/h, mean temperature
    assert round(v1) == 431
    x = read("design", "demand_design_average") / 35 * v1 / 510
    assert round(x, 3) == 0.603 and round(v1 / 510, 3) == 0.845
    w1 = 3.5 * 88.593 * 510 / 3600 / 0.7355 * ((683 / 88.593) ** (2 / 7) - 1)  # kW
    assert round(w1, 1) == 47.3
    s = 1.04 / 0.9916
    saved = w1 * (0.2654 + 0.7346 * x - s * (0.0704 + 0.9212 * x))
    assert math.isclose(saved, read("design", "compressor_vsd_saving"), abs_tol=0.02)
    full = v1 / 510                                          # at full product nothing is saved
    assert 0.2654 + 0.7346 * full < s * (0.0704 + 0.9212 * full)
