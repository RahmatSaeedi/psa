"""Second routes for chapter 34: counting, time steps, random filling orders, hand values."""
import itertools
import math

from ch34 import assembly as S


def test_schedule_by_all_chains():
    """The total time is the longest chain of tasks; found here by listing every chain."""
    def chains(k):
        before = S.TASKS[k][1]
        return [[k]] if not before else [c + [k] for b in before for c in chains(b)]
    longest = max(sum(S.TASKS[k][0] for k in c) for e in S.TASKS for c in chains(e))
    s, total = S.schedule(S.TASKS)
    assert total == longest == 111
    for k in S.TASKS:                                  # a delay equal to the float costs nothing
        for extra in (0, 5):
            t = dict(S.TASKS); t[k] = (S.TASKS[k][0] + s[k][2] + extra, S.TASKS[k][1])
            assert math.isclose(S.schedule(t)[1], total + extra)


def test_vessel_area_by_slices():
    n, a = 20000, 0.0                                  # one 2:1 head, D = 1: z = 0.25 cos u, r = 0.5 sin u
    for k in range(n):
        u = (k + .5) * math.pi / 2 / n
        a += 2 * math.pi * .5 * math.sin(u) * math.hypot(.5 * math.cos(u), .25 * math.sin(u)) * math.pi / 2 / n
    area, length = S.shell_area(1.0, 1.9)
    assert math.isclose(area, math.pi * length + 2 * a, rel_tol=1e-6)
    assert math.isclose(math.pi / 4 * length + math.pi / 12, 1.9)


def test_level_by_hand():
    assert math.isclose(S.level(14.2, .4, 200, 100, .25, .8), 13.8 * 2 / .2)


def test_film_solves_the_balance():
    z, t, h = 1.3, 45.0, 1e-4
    flux = lambda zz, tt: 1000 * S.G0 * S.film(zz, tt)**3 / 3e-3             # noqa: E731
    left = (S.film(z, t + h) - S.film(z, t - h)) / (2 * h)
    right = -(flux(z + h, t) - flux(z - h, t)) / (2 * h)
    assert math.isclose(left, right, rel_tol=1e-5)


def test_equal_rinses_are_best():
    best = min(((1 / ((1 + a) * (1 + b) * (1 + 60 - a - b)), a, b)
                for a, b in itertools.product(range(1, 59), repeat=2) if a + b < 60))
    assert best[1:] == (20, 20)
    assert math.isclose(S.after_rinses(1, 1, 20, 3), best[0])
    assert math.isclose(S.after_rinses(2000, 1, 20, 60, 300), 300)


def test_wet_bulb_balance_and_magnus():
    t = S.wet_bulb(20, -40)
    assert math.isclose(S.RHO_AIR * S.CP_AIR * (20 - t), S.L_V * (S.vapour(t) - S.vapour(-40, t)), rel_tol=1e-6)
    assert abs(S.p_sat(20) - 2339) < 8                 # Pa, tables


def test_dry_time_from_the_vapour_pressures():
    """Same time from the pressure difference and the gas law, for a surface kept at 20 C."""
    per_m3 = (S.p_sat(20) - S.p_sat(-40)) * S.M_W / (S.R * 293.15)
    assert math.isclose(S.dry_time(1.0, 60, 20, -40), 1 / (60 * per_m3), rel_tol=1e-9)


def test_smaller_bed_takes_water_faster():
    """k of the plate goes with length^-1/2; the open time per kg and area falls with it."""
    assert math.isclose(S.k_plate(1.0, 0.6) / S.k_plate(1.0, 1.0), 0.6**-0.5, rel_tol=1e-9)


def test_drying_gas_in_time_steps():
    c, dt, V, q = 1.0, 0.01, 1.9, 60 / 3600
    for _ in range(int(300 / dt)):
        c -= c * q / V * dt
    assert math.isclose(c, math.exp(-300 * q / V), rel_tol=1e-3)


def test_fall_in_time_steps():
    vt, v, z, dt = S.terminal(.0016, 1033), 0.0, 0.0, 1e-5
    while z < 1.0:
        v += S.G0 * (1 - (v / vt)**2) * dt
        z += v * dt
    assert math.isclose(v, S.fall(1.0, vt), rel_tol=1e-3)


def test_settling_keeps_the_mass():
    x = S.sink(1.5, 594.2, 636.6)
    assert math.isclose(1.5 * 594.2, (1.5 - x) * 636.6)
    assert abs(x - .100) < 2e-4


def test_project_vessel_repeats_the_design():
    """Balls and space of the project vessel against companion/design; volume by slices."""
    d = lambda k: S.read("design", k)                                              # noqa: E731
    D, layer = d("vessel_inner_diameter"), d("bed_balls_height")
    mass, volume = S.ball_mass(S.constant("internals_ball_density"), D, layer)
    assert math.isclose(mass, d("vessel_ball_mass"), abs_tol=.06)
    n = 4000
    head = sum(math.pi / 4 * D**2 * (1 - ((k + .5) / n)**2) * D / 4 / n for k in range(n))
    assert math.isclose(volume, 2 * head + d("bed_area") * layer, rel_tol=1e-3)
    space = 1000 * (d("vessel_shell_length") - d("bed_guard_height"))
    assert math.isclose(space, d("vessel_zeolite_space"), abs_tol=.6)
    loosest = S.constant("packing_loose") * d("bed_bulk_density") / (1 - S.constant("lilsx_bed_void_fraction"))
    assert d("bed_height") < S.bed_length(d("bed_zeolite_mass"), loosest, d("bed_area")) < space / 1000
    assert S.hold_force(d("bed_pressure_drop_max") * 1e5, d("bed_zeolite_mass"), d("bed_area")) < 0


def test_upper_head_repeats_the_design():
    """Free space above the strainer of N2 by slices, balls poured and open area by the published values."""
    d = lambda k: S.read("design", k)                                              # noqa: E731
    D = d("vessel_inner_diameter")
    b, low, n = D / 4, D / 4 - d("vessel_strainer_length_top") / 1000, 4000
    dz = (b - low) / n
    free = sum(math.pi / 4 * D**2 * (1 - ((low + (k + .5) * dz) / b)**2) * dz for k in range(n))
    assert math.isclose(free, S.free_above(D, low), rel_tol=1e-6)
    assert math.isclose(S.free_above(D, 0), math.pi * D**3 / 24) and abs(S.free_above(D, b)) < 1e-12
    assert math.isclose(1000 * free, d("vessel_top_free_volume"), abs_tol=.06)
    rho = S.constant("internals_ball_density")
    full = S.ball_mass(rho, D, d("bed_balls_height"))[0]
    assert math.isclose(full - rho * free, d("vessel_ball_mass_poured"), abs_tol=.06)
    v = S.vessel
    bore = v.STRAINER_OD - 2 * v.STRAINER_T
    holes = v.HOLE**2 * math.pi / 4 / (v.PITCH**2 * math.sqrt(3) / 2) * (v.MESH / (v.MESH + v.WIRE))**2
    ratio = S.strainer_ratio(holes, v.STRAINER_OD, v.STRAINER_T, d("vessel_strainer_length_top"))
    assert math.isclose(ratio, d("vessel_strainer_open_ratio_top"), abs_tol=.006) and ratio > 1
    speed = d("bed_velocity_down_max") * d("bed_area") / (math.pi * bore**2 / 4e6)
    assert math.isclose(speed, d("vessel_nozzle_velocity_equalise"), abs_tol=.06)


def test_settled_project_bed_misses_the_peak():
    """Loose bed (71 mm) and bed of the design density (56 mm): product per hour by hand, without the program."""
    d = lambda k: S.read("design", k)                                              # noqa: E731
    for low, high, shown in ((594.2, 631.4, 32.8), (0.61, 0.64, 33.2)):
        volume = 0.2827 * 1.2 * (1 - low / high)
        lost = 0.5 * volume * (3.973 - 1.043) * 1e5 / (8.314 * 298.15)             # mol in half a cycle
        left = d("train_capacity") - lost * 3600 / d("cycle_half_time") / 44.615
        assert abs(left - shown) < 0.06 and left < d("demand_design_peak")


def test_purge_cycles_by_counting_moles():
    air, total = 1.0, 1.0                              # vessel at P_L holds one mole, all of it air
    for _ in range(4):
        total += 3.0                                   # filled to 4 P_L with clean gas
        air, total = air / total, 1.0                  # vented back to P_L
    assert math.isclose(air, 4.0**-4)
    assert S.cycles(100, 4) == 4


def test_dead_end_by_finite_differences():
    n, L, D = 60, .3, S.d_o2_n2(20)
    dx = L / n; dt = .4 * dx * dx / D; y = [1.0] * n; t = 0.0
    while y[-1] > .01:
        new = [y[i] + D * dt / dx**2 * ((y[i - 1] if i else -y[0]) - 2 * y[i] + (y[i + 1] if i < n - 1 else y[i]))
               for i in range(n)]
        y, t = new, t + dt
    assert math.isclose(t, S.dead_leg(L, 100, D), rel_tol=5e-3)


def test_pressure_cycles_need_mixing_in_the_leg():
    """Without a hold the piston gives the air back: nothing leaves. A very long hold leaves nothing."""
    assert math.isclose(S.leg_cycles(0), 1.0, rel_tol=1e-9)
    assert S.leg_cycles(20 * 3600) < 1e-6
    # one cycle without volume change (r = 1) is plain diffusion: compare with the long-time formula
    t = S.dead_leg(.3, 10, S.d_o2_n2(20))
    assert math.isclose(S.leg_cycles(t, n_cycles=1, r=1.0, steps=600), .1, rel_tol=.02)


def test_cooling_in_shells():
    """Mean temperature of the cylinder by explicit steps over 40 shells."""
    n, R, al = 40, .5, 2.68e-7
    dr = R / n; dt = .2 * dr * dr / al; y = [1.0] * n; t = 0.0
    while t < 48 * 3600:
        flow = [0.0] + [i * dr * (y[i] - y[i - 1]) / dr for i in range(1, n)] + [R * (0 - y[-1]) / (dr / 2)]
        y = [y[i] + al * dt * (flow[i + 1] - flow[i]) / ((i + .5) * dr * dr) for i in range(n)]
        t += dt
    mean = sum(y[i] * (2 * i + 1) for i in range(n)) / n**2
    assert math.isclose(mean, S.cooling(t / 3600, R, al), rel_tol=.01)
    fo = al * 48 * 3600 / R**2
    assert math.isclose(mean, .692 * math.exp(-5.783 * fo), rel_tol=.06)


def test_stop_test_by_time_steps():
    g, q, V = 6.6e-3, 60.0, 1.9                        # kg/h, m3/h, m3
    low, high = S.hidden(g, q, V, .25)
    x, dt = 0.0, 1e-5
    for _ in range(int(.5 / dt)):
        x += (g - q * x) / V * dt
    assert math.isclose(x, low, rel_tol=1e-3)
    assert math.isclose(x + g * .25 / V, high, rel_tol=1e-3)
    assert math.isclose(high / low, 1 + q * .25 / V)


def test_capture_uncertainty_by_shifting_the_input():
    a = S.level(14.2, .4, 200, 100, .25, .8)
    b = S.level_error(.3, 200, 100, .25, .8)
    shift = a - S.level(14.2, .4, 200, 100, .25, .88)
    assert math.isclose(S.level_error_all(a, b, .8, .08), math.hypot(b, shift), rel_tol=.1)


def test_sealed_vessel_keeps_its_moles():
    p2 = S.sealed_pressure(1.5e5, 25, 0, 1.414, 750)
    n = lambda p, t: p * 1.414 / (S.R * (t + 273.15)) + 750 * S.n2_loading(p, t)      # noqa: E731
    assert math.isclose(n(p2, 0), n(1.5e5, 25), rel_tol=1e-9)
    assert math.isclose(S.sealed_pressure(1.5e5, 25, 0, 1.9, 0), 1.5e5 * 273.15 / 298.15, rel_tol=1e-9)
