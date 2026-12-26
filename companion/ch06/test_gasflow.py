"""Hand calculations, published values and second routes for chapter 6."""
import math

from ch06 import gasflow as g


def test_published_air_properties():
    assert math.isclose(g.viscosity(288.15), 1.7894e-5, rel_tol=1e-4)      # USSA 1976, Table 10
    assert math.isclose(g.sound_speed(288.15), 340.29, abs_tol=0.02)
    assert math.isclose(g.density(101325, 288.15), 1.2250, abs_tol=1e-4)


def test_laminar_flow_by_shells():
    """Second route: integrate the shear stress inward shell by shell, then add the flow."""
    mu, D, L, dp, n = 1.85e-5, 0.002, 3.0, 1000.0, 4000
    a, h = D / 2, D / 2 / n
    u = Q = 0.0
    for k in range(n, 0, -1):
        r = (k - 0.5) * h
        u += dp * r / (2 * L) / mu * h / 2
        Q += 2 * math.pi * r * h * u
        u += dp * r / (2 * L) / mu * h / 2
    assert math.isclose(g.laminar_drop(Q, L, D, mu), dp, rel_tol=1e-5)
    assert a > 0


def test_laminar_drop_equals_darcy_with_64():
    mu, D, L, Q, rho = 1.85e-5, 0.002, 3.0, 8.3e-6, 1.2
    v = Q / g.area(D)
    f = g.friction(rho * v * D / mu, 0)
    assert math.isclose(f * L / D * rho * v * v / 2, g.laminar_drop(Q, L, D, mu), rel_tol=1e-12)


def test_colebrook_solves_its_equation_and_haaland_is_near():
    for Re in (1e4, 4e5, 1e7):
        for rel in (1e-5, 1e-3, 2e-2):
            f = g.friction(Re, rel)
            assert abs(1 / math.sqrt(f) + 2 * math.log10(rel / 3.7 + 2.51 / Re / math.sqrt(f))) < 1e-9
            assert abs(g.haaland(Re, rel) / f - 1) < 0.02


def test_moody_value_read_from_a_handbook():
    # DOE-HDBK-1012/3-92 p. 32: Re 40 000, relative roughness 0.01, f = 0.04 read from the chart
    assert abs(g.friction(4e4, 0.01) - 0.04) < 0.0011


def test_isothermal_pipe_by_small_steps():
    """Second route: march along the pipe, dP = -(f/D rho v2/2) dx - d(G v)."""
    n, P1, D, total = 10.0, 6e5, 0.032, 19.23
    G = n * g.M / g.area(D)
    P, steps = P1, 40000
    for _ in range(steps):
        rho = g.density(P)
        wall = total / steps * G * G / (2 * rho)
        P -= wall / (1 - G * G / (rho * P))         # speeding up: dP (1 - G^2/(rho P))
    assert math.isclose(P, g.isothermal(n, P1, D, total), rel_tol=2e-4)


def test_nozzle_against_table_and_search():
    assert math.isclose(g.critical_ratio(), 0.5283, abs_tol=5e-5)          # NACA 1135, M = 1
    grid = [k / 10000 for k in range(1, 10000)]
    flux = [math.sqrt(r ** (2 / 1.4) - r ** (2.4 / 1.4)) for r in grid]
    assert abs(grid[flux.index(max(flux))] - g.critical_ratio()) < 1e-4
    # at the throat the speed equals the local speed of sound
    P, T = 6e5 * g.critical_ratio(), 300 * 2 / 2.4
    assert math.isclose(g.nozzle(6e5, 0), g.density(P, T) * g.sound_speed(T), rel_tol=1e-9)


def test_nozzle_by_integrating_bernoulli():
    P1, P2, n = 6e5, 4.5e5, 20000
    half = 0.0
    for k in range(n):
        P = P2 + (P1 - P2) * (k + 0.5) / n
        half += (P1 - P2) / n / (g.density(P1) * (P / P1) ** (1 / 1.4))
    v2 = math.sqrt(2 * half)
    rho2 = g.density(P1) * (P2 / P1) ** (1 / 1.4)
    assert math.isclose(rho2 * v2, g.nozzle(P1, P2), rel_tol=1e-6)


def test_valve_constants_of_a_maker():
    # Fisher catalogue 12: N8 = 94.8 and N6 = 27.3 for Cv; Kv = 0.865 Cv
    assert abs(math.sqrt(1000 * 1e5 * 1e-3 / g.R) - 94.8 / 0.865) < 0.2
    assert abs(math.sqrt(1000) - 27.3 / 0.865) < 0.1
    # its steam example: 125 000 lb/h, 514.7 psia, 1.0434 lb/ft3, x 0.49, Y 0.73, Fp 0.95 -> Cv 176
    w, rho, P1 = 125000 * 0.45359, 1.0434 * 16.0185, 514.7 * 0.0689476
    Kv = w / (31.623 * 0.73 * math.sqrt(0.49 * P1 * rho))
    assert abs(Kv / (0.865 * 0.95 * 176) - 1) < 0.01


def test_valve_flow_stops_growing_at_xT():
    f = lambda x: g.valve_mass_flow(40, 6e5, 6e5 * (1 - x), 0.7)           # noqa: E731
    assert f(0.69) < f(0.7) == f(0.9)
    xs = [k / 1000 for k in range(1, 1000)]
    free = [(1 - x / 2.1) * math.sqrt(x) for x in xs]
    assert abs(xs[free.index(max(free))] - 0.7) < 2e-3


def test_lift_velocity_balances_the_weight():
    for P in (1e5, 6e5):
        u = g.lift_velocity(P)
        weight = 0.61 * (1035 - g.density(P)) * 9.80665
        assert math.isclose(sum(g.ergun(u, g.density(P), g.viscosity())), weight, rel_tol=1e-9)
        assert abs(g.wen_yu(P)[0] / u - 1) < 0.15           # a separate published correlation


def test_ergun_by_hand():
    # a = 150 x 1e-5 x 0.36 / (0.064 x 1e-6) = 8437.5; b = 1.75 x 1 x 0.6 / (0.064 x 1e-3) = 16406
    a, b = g.ergun(1.0, 1.0, 1e-5, 1e-3, 0.4)
    assert math.isclose(a, 8437.5) and math.isclose(b, 16406.25)


def test_line_and_open_valve_in_series():
    """Second route: march along the line with small steps, then ask what the valve passes."""
    total = 13.264
    n, Px = g.line_and_valve(6e5, 0.050, total, 40, 0.7)
    G, P, steps = n * g.M / g.area(0.050), 6e5, 40000
    for _ in range(steps):
        rho = g.density(P)
        P -= total / steps * G * G / (2 * rho) / (1 - G * G / (rho * P))
    assert math.isclose(P, Px, rel_tol=1e-3)
    assert math.isclose(g.valve_mass_flow(40, P, 1e5, 0.7) / g.M, n, rel_tol=1e-3)


def test_ergun_balance_in_reynolds_and_archimedes():
    P = 6e5
    Re = g.density(P) * g.lift_velocity(P) * g.DP / g.viscosity()
    left = 1.75 / g.EPS**3 * Re**2 + 150 * (1 - g.EPS) / g.EPS**3 * Re
    assert math.isclose(left, g.wen_yu(P)[1], rel_tol=2e-4)
