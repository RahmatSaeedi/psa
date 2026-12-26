"""Second routes for chapter 37: step-by-step motion, sums over slices, random trials."""
import math
import random

from ch37 import install37 as I


def test_tipping_by_stepping_a_rigid_block():
    """A free block under a steady sideways acceleration starts to turn at k = b/2h."""
    def turns(k, b=.8, h=1.4):
        ang, vel = 0.0, 0.0
        for _ in range(2000):
            x, y = b / 2 * math.cos(ang) - h * math.sin(ang), h * math.cos(ang) + b / 2 * math.sin(ang)
            vel = max(0.0, vel + (k * y - x) * 1e-3)
            ang += vel * 1e-3
        return ang > 0
    assert not turns(.285) and turns(.287)


def test_bolt_tension_balances_moments_and_mass_matters_only_with_bolts():
    w, k, lam, h, b, d = 11.768, .6448, .7925, 1.4, .8, .75
    t = I.bolt_tension(w, k, lam, h, b, d, 2)
    assert math.isclose(w * k * h, lam * w * b / 2 + 2 * t * d, rel_tol=1e-12)
    assert math.isclose(I.bolt_tension(2 * w, k, lam, h, b, d, 2), 2 * t)
    assert I.bolt_tension(w, .2, lam, h, b, d, 2) == 0


def test_seismic_rule_and_its_limits():
    assert math.isclose(I.seismic_coefficient(1, 2.5, 2.5, 1), .4)
    assert math.isclose(I.seismic_coefficient(1, 1, 5, 1), .3)
    assert math.isclose(I.seismic_coefficient(1, 2.5, 1.25, 1.5, 1), 2.4)


def test_pad_pressure_by_adding_strips():
    for n, m in ((36.0, 5.0), (36.0, 12.9)):
        e, q, a = I.contact_pressure(n, m, 1.4, 2.4)
        s = q / a if a < 1.4 else (q - (2 * n / (1.4 * 2.4) - q)) / 1.4
        dx, force, moment = 1e-5, 0.0, 0.0
        for j in range(int(1.4 / dx)):
            x = (j + .5) * dx
            p = max(0.0, q - s * x)
            force += p * dx * 2.4
            moment += p * dx * 2.4 * (.7 - x)
        assert math.isclose(force, n, rel_tol=1e-3) and math.isclose(moment, m, rel_tol=2e-3)


def test_slings_by_components():
    f1, f2 = I.two_hooks(8.826, .7, 1.3, 1.2)
    l1, l2 = math.hypot(.7, 1.2), math.hypot(1.3, 1.2)
    assert math.isclose(f1 * .7 / l1, f2 * 1.3 / l2)
    assert math.isclose((f1 / l1 + f2 / l2) * 1.2, 8.826)
    assert math.isclose(I.sling(10, 2, math.pi / 3), 10)


def test_room_air_heats_by_the_chosen_rise():
    v = I.heat_air(30e3, 5, 315.15, I.P_HERAT)
    kg = v * I.P_HERAT * .028965 / (I.R * 315.15)
    assert math.isclose(kg * 1005 * 5, 30e3, rel_tol=2e-3)
    vs, dt = I.stack_flow(3e3, .5, 2.5, 315.15, I.P_HERAT)
    assert math.isclose(I.heat_air(3e3, dt, 315.15, I.P_HERAT), vs, rel_tol=1e-6)


def test_jet_keeps_momentum_and_gas_over_the_profile():
    """Gaussian profiles with 5d/x carry the momentum and the gas of the pipe."""
    d, x, dr = .1, 3.0, 1e-4
    mom = gas = 0.0
    for j in range(20000):
        r = (j + .5) * dr
        u = 5 * d / x * math.exp(-50 * r * r / x / x)
        mom += u * u * 2 * math.pi * r * dr
        gas += u * u * 2 * math.pi * r * dr          # c has the same profile
    assert math.isclose(mom, math.pi / 4 * d * d, rel_tol=1e-3)
    assert math.isclose(gas, math.pi / 4 * d * d, rel_tol=1e-3)
    assert math.isclose(I.axis_fraction(I.safe_distance(.1, .10, .195), .1, .10), .195)


def test_recirculation_by_oxygen_balance():
    y, yw = I.recirculation(.2)
    feed, prod = 1.0, I.PSI * y / I.YP
    assert math.isclose(feed * y, prod * I.YP + (feed - prod) * yw, rel_tol=1e-9)
    assert math.isclose(y, .8 * I.Y0 + .2 * yw, rel_tol=1e-9)


def test_beam_by_integrating_the_curvature():
    _, i, w = I.tube(.028, .0009)
    n, L = 20000, 2.0
    h = L / n
    slope, defl, low = 0.0, 0.0, 0.0
    ei = I.E_CU * i
    slope = -w * L ** 3 / (24 * ei)
    for j in range(n):
        x = (j + .5) * h
        slope += w * x * (L - x) / 2 / ei * h
        defl += slope * h
        low = min(low, defl)
    s, st = I.span(.028, .0009, L)
    assert abs(defl) < 1e-3 * s and math.isclose(-low, s, rel_tol=1e-3)
    assert math.isclose(st, w * L * L / 8 * .014 / i)


def test_offset_against_the_copper_tube_handbook():
    """L (ft) = 7.68 sqrt(d e) with d and e in inches."""
    assert math.isclose(I.offset_leg(1.125 * .0254, .0254), 7.68 * math.sqrt(1.125) * .3048, rel_tol=1e-3)


def test_two_lists_by_random_inspections():
    rng, left, est, real = random.Random(5), [], [], []
    for _ in range(20000):
        a = [rng.random() < .75 for _ in range(32)]
        b = [rng.random() < .625 for _ in range(32)]
        m = sum(p and q for p, q in zip(a, b))
        n, found, rest, _ = I.two_lists(sum(a), sum(b), m)
        est.append(n)
        real.append(32 - found)
    mean = sum(est) / len(est)
    sd = math.sqrt(sum((v - mean) ** 2 for v in est) / len(est))
    assert abs(mean - 32) < .5 and math.isclose(sum(real) / len(real), 3.0, rel_tol=.03)
    assert abs(sd - I.two_lists(24, 20, 15)[3]) < .4
    # half of the faults easy (0.9), half hard (0.3): the estimate falls short
    n1 = n2 = both = 0
    for j in range(200000):
        p = .9 if j % 2 else .3
        a, b = rng.random() < p, rng.random() < p
        n1, n2, both = n1 + a, n2 + b, both + (a and b)
    assert abs(n1 * n2 / both / 200000 - .8) < .01


def test_corner_by_moving_a_real_rectangle():
    assert math.isclose(I.corner(1.2, 1.2, .8), 2 * math.sqrt(2) * 1.2 - 1.6, rel_tol=1e-6)
    L = I.corner(1.2, 1.5, .8)

    def fits(length):
        for k in range(1, 900):
            t = math.radians(k / 10)
            # outer side from (length cos t, 0) to (0, length sin t); inner corner (1.5, 1.2)
            if 1.5 * math.sin(t) + 1.2 * math.cos(t) - length * math.sin(t) * math.cos(t) < .8:
                return False
        return True
    assert fits(L - .002) and not fits(L + .002)


def test_air_through_the_bed_against_the_full_ergun_equation():
    """Add the second Ergun term and the loss of both openings: the bed alone decides."""
    dp = I.draught_pressure(2, 5, 293)
    u = I.bed_velocity(dp, 1.2)
    eps, d, rho, mu = I.VOID, I.PELLET, 1.2, 1.8e-5
    bed = (150 * mu * (1 - eps) ** 2 * u / (eps ** 3 * d ** 2) + 1.75 * rho * (1 - eps) * u * u / (eps ** 3 * d)) * 1.2
    openings = 2 * rho / 2 * (u * (.6 / .05) ** 2 / .6) ** 2
    assert math.isclose(bed + openings, dp, rel_tol=2e-3)


def test_closed_vessel_without_zeolite_is_the_gas_law_and_with_it_conserves_nitrogen():
    p = I.sealed_pressure(1.12e5, 30, -15, 1.41, 0.0)
    assert math.isclose(p, 1.12e5 * 258.15 / 303.15, rel_tol=1e-6)
    p = I.sealed_pressure(1.12e5, 30, -15, 1.41, 750.0)
    qs, b0, heat = (I.constant(n) for n in ("lilsx_saturation", "lilsx_n2_b0", "lilsx_n2_heat"))

    def moles(pa, t):
        b = b0 * 1e-3 * math.exp(heat / (I.R * t))
        return pa * 1.41 / (I.R * t) + 750 * qs * b * pa / (1 + b * pa)
    assert math.isclose(moles(p, 258.15), moles(1.12e5, 303.15), rel_tol=1e-6) and p < .3e5


def test_buckling_by_integrating_the_bent_column():
    """At the Euler force a bent column returns to the axis exactly at its other end."""
    area, i, _ = I.tube(.028, .0009)
    L, n = 2.0, 40000
    f = math.pi ** 2 * I.E_CU * i / L ** 2
    y, v, h = 0.0, 1.0, L / n
    for _ in range(n):
        v -= f * y / (I.E_CU * i) * h
        y += v * h
    assert abs(y) < 1e-3 and math.isclose(f / area, 26.6e6, rel_tol=2e-3)


def test_drain_open_end_and_cylinders_by_hand():
    assert math.isclose(I.drain_rate(1, .02, .01), .01 * 18.01528 * 3.6)
    per, n = I.cylinders(12, 3, 2, .040, 150e5, 10e5, 293.15)
    assert math.isclose(per, .040 * 140e5 / (8.314462618 * 293.15) * .02241397, rel_tol=1e-5) and n == 14
    assert math.isclose(I.crane_load(9, 12000, 1.5, 1, 4 / 3) * 8 * 4 / 3, 18000)


def test_bolts_on_a_ring_by_adding_the_moment_of_every_bolt():
    """Pull grows with the distance from the axis of bending; the weight is shared equally."""
    w, k, lam, h, circle, n = 7.463, .6448, .7925, 1.34, .7, 8
    top = I.ring_tension(w, k, lam, h, circle, n) + lam * w / n           # part made by the moment
    ring = [circle / 2 * math.cos(2 * math.pi * j / n) for j in range(n)]
    assert math.isclose(sum(top * x / (circle / 2) * x for x in ring), k * w * h, rel_tol=1e-9)
    assert I.ring_tension(w, .01, lam, h, circle, n) == 0


def test_filling_pressure_goes_back_to_the_least_pressure():
    p = I.filling_pressure(1.10, 25, -15, I.SEAL_GAS, I.SEAL_MASS)
    assert math.isclose(I.sealed_pressure(p * 1e5, 25, -15, I.SEAL_GAS, I.SEAL_MASS), 1.10e5, rel_tol=1e-6)
    assert math.isclose(p, I.read("ch34", "example_seal_pressure"), rel_tol=1e-4)
    gas_only = I.filling_pressure(.95, 30, -15, I.SEAL_GAS, 0.0)
    assert math.isclose(gas_only, .95 * 303.15 / 258.15, rel_tol=1e-6)


def test_relations_of_the_chapter_give_the_published_values_of_the_project():
    d = lambda key: I.read("design", key)                                  # noqa: E731
    feed = d("train_capacity") * d("product_purity") / (d("recovery_design") * I.Y0)
    assert math.isclose(feed, d("feed_flow"), rel_tol=1e-3)
    assert math.isclose(I.heat_air(900 * d("room_heat"), 20, 315.15, I.P_HERAT), d("room_duct_flow"), rel_tol=5e-3)
    assert math.isclose(I.heat_air(100 * d("room_heat"), 6, 315.15, I.P_HERAT), d("room_air_flow"), rel_tol=5e-3)
