"""Chapter 26: every formula against a hand calculation or a second route."""
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from ch26 import filling26 as f  # noqa: E402
from ch26 import realgas26 as g  # noqa: E402
from ch26 import receiver26 as r  # noqa: E402

BAR, T0 = 1e5, 293.15


def test_ripple_by_steps():
    a = r.ripple(0.4, 0.55, 43, 3, 298.15)
    assert a == pytest.approx(8.314462618 * 298.15 * 0.4 * 0.45 * 43 / 3)
    assert r.simulate(0.4, 0.55, 43, 3, 298.15, 6e5) == pytest.approx(a, rel=2e-3)


def test_starts_maximum_by_search():
    best = max((1 / sum(r.on_off(0.5, q / 1000, 3, 5e4, 298.15)), q) for q in range(1, 500))
    assert best[1] == 250
    assert best[0] == pytest.approx(r.starts_max(0.5, 3, 5e4, 298.15))


def test_discharge_limits():
    """Strong wall: isothermal formula. No wall: P/n^gamma constant."""
    n, V, T = 0.4, 3.0, 298.15
    t, _ = r.discharge(V, 6e5, 5.2e5, T, 1e4, n)
    assert t * n == pytest.approx(r.usable(V, 6e5, 5.2e5, T), rel=5e-3)
    t, Tg = r.discharge(V, 6e5, 5.2e5, T, 0, n)
    n0 = 6e5 * V / (r.R * T)
    assert t * n / n0 == pytest.approx(1 - (5.2 / 6) ** (1 / 1.4), rel=2e-3)
    assert Tg / T == pytest.approx((5.2 / 6) ** (0.4 / 1.4), rel=1e-3)


def test_fit_against_densities():
    for d in g.DATA:
        assert g.density(d["P_bar"] * BAR, d["T_K"]) == pytest.approx(d["rho_mol_L"] * 1000, rel=3e-3)


def test_energy_not_used_in_the_fit():
    """u at 150 bar minus u at 10 bar: NIST energies against the virial equation of the densities."""
    for T in (273.15, 293.15, 333.15):
        x = {d["P_bar"]: d for d in g.DATA if abs(d["T_K"] - T) < 0.01}
        nist = 1000 * (x[150]["u_kJ_mol"] - x[10]["u_kJ_mol"])
        ours = g.u_res(x[150]["rho_mol_L"] * 1000, T) - g.u_res(x[10]["rho_mol_L"] * 1000, T)
        assert ours == pytest.approx(nist, rel=0.03)


def test_heat_ideal_limit_and_nist():
    V = 0.05
    assert f.heat_isothermal(V, 1e4, 2e4, T0) == pytest.approx(V * 1e4, rel=2e-3)
    rows = sorted((d for d in g.DATA if abs(d["T_K"] - T0) < 0.01 and 10 <= d["P_bar"] <= 150), key=lambda d: d["P_bar"])
    q = 0.0                                    # h dn - d(n u) with NIST h and u
    for a, b in zip(rows, rows[1:]):
        q += (a["h_kJ_mol"] + b["h_kJ_mol"]) / 2 * (b["rho_mol_L"] - a["rho_mol_L"])
    q -= rows[-1]["rho_mol_L"] * rows[-1]["u_kJ_mol"] - rows[0]["rho_mol_L"] * rows[0]["u_kJ_mol"]
    assert f.heat_isothermal(V, 1e6, 15e6, T0) == pytest.approx(q * 1000 * V * 1000, rel=0.01)


def test_adiabatic_filling_of_chapter_7():
    e = f.fill(0.05, 1e6, 15e6, T0, 1, 60, 461, 0, 0, real=False)[-1]
    gam = g.CP / g.CV
    assert e[2] == pytest.approx(e[1] / (1e6 / T0 + (e[1] - 1e6) / (gam * T0)), rel=1e-3)


def test_filling_step_size_and_slow_limit():
    slow = f.fill(0.05, 1e6, 15e6, T0, 1200, 60, 461, 90, 10.5)[-1]
    assert slow[2] - T0 < 2.5
    assert f.settled(slow[4], 0.05, T0) == pytest.approx(15e6, rel=0.015)


def test_mean_log_by_sum():
    n = 20000
    s = sum(math.log((10 + 140 * (i + 0.5) / n) / 5.5) for i in range(n)) / n
    assert f.mean_log(10, 150, 5.5) == pytest.approx(s, rel=1e-6)


def test_ratio_limit_inverts_stage():
    x = f.ratio_limit(313.15, 443.15, 0.8)
    assert f.stage_out(313.15, x, 0.8) == pytest.approx(443.15)


def test_mean_staged_by_sum():
    n = 4000
    s = sum(f.staged(313.15, (10 + 140 * (i + 0.5) / n) / 5.5, 4, 1) for i in range(n)) / n
    assert f.mean_staged(313.15, 5.5, 10, 150, 4) == pytest.approx(s, rel=1e-5)


def test_cold_cylinder_against_nist():
    """Pressure at -20 C of a cylinder with the NIST density of 150 bar and 20 C: NIST rows, interpolated."""
    rho = next(d["rho_mol_L"] for d in g.DATA if abs(d["T_K"] - T0) < .01 and d["P_bar"] == 150)
    rows = sorted({(d["rho_mol_L"], d["P_bar"]) for d in g.DATA if abs(d["T_K"] - 253.15) < .01})
    a, b = next((x, y) for x, y in zip(rows, rows[1:]) if x[0] <= rho <= y[0])
    p = a[1] + (b[1] - a[1]) * (rho - a[0]) / (b[0] - a[0])
    assert g.pressure(rho * 1000, 253.15) / BAR == pytest.approx(p, rel=3e-3)


def test_adiabatic_time_by_steps():
    t, _ = r.discharge(3.0, 5.4334e5, 5.2009e5, 298.15, 0, 0.4157)
    assert r.adiabatic_time(3.0, 5.4334e5, 5.2009e5, 298.15, 0.4157) == pytest.approx(t, rel=3e-3)


def test_start_pressure_inverts_time():
    p = r.start_pressure(3.0, 5.2e5, 298.15, 0.4157, 300)
    assert r.usable(3.0, p, 5.2e5, 298.15) / 0.4157 == pytest.approx(300)


def test_project_values_are_the_published_ones():
    from bookdata import read
    from ch26 import results26
    x = results26.project()
    for ours, key, tol in (("need", "oxygen_tank_pressure_needed", .006), ("gas", "oxygen_tank_gas", .006),
                           ("minutes", "oxygen_tank_time_peak", .06), ("event", "oxygen_tank_event_pressure", .006),
                           ("ratio", "delivery_booster_ratio", .006), ("hot", "delivery_booster_temperature", .6),
                           ("power", "delivery_booster_power", .006), ("starts", "oxygen_tank_starts", .006),
                           ("count", "manifold_cylinder_count", 0), ("banks", "manifold_bank_count", 0),
                           ("refill", "manifold_refill_time", .6), ("cooling", "oxygen_tank_time_cooling", .06),
                           ("adiabatic", "oxygen_tank_time_adiabatic", .06), ("length", "oxygen_tank_shell_length", .006),
                           ("restart", "oxygen_tank_restart_gas", .006), ("volume", "oxygen_tank_volume_restart", .006),
                           ("win_back", "oxygen_tank_refill_time", .6)):
        assert x[ours] == pytest.approx(read("design", key), abs=tol), key


def test_back_flow():
    assert r.equal_pressure(0.5, 150, 3, 6) == pytest.approx(93 / 3.5)


def test_tank_shape_by_slices():
    """Volume and surface of the head as a stack of rings: half ellipse of height D/4."""
    D, n = 1.2, 4000
    vol = area = 0.0
    x = lambda a: D / 2 * math.cos(a)          # noqa: E731
    z = lambda a: D / 4 * math.sin(a)          # noqa: E731
    for i in range(n):
        a, b = math.pi / 2 * i / n, math.pi / 2 * (i + 1) / n
        m = (x(a) + x(b)) / 2
        vol += math.pi * m * m * (z(b) - z(a))
        area += 2 * math.pi * m * math.hypot(x(b) - x(a), z(b) - z(a))
    L, S = r.tank_shape(3.5, D)
    assert math.pi / 4 * D * D * L + 2 * vol == pytest.approx(3.5, rel=1e-5)
    assert S == pytest.approx(math.pi * D * L + 2 * area, rel=1e-5)
