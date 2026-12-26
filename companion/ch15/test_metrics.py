import math
import random

from ch15 import ch15_checks as C
from ch15 import metrics as M


def close(a, b, tol=1e-9):
    assert math.isclose(a, b, rel_tol=tol, abs_tol=1e-12), (a, b)


def test_mean_purity_by_mixing_the_pieces_in_a_tank():
    fw, tm = M.mean_purity([(20, 1.2, .95), (10, .4, .83)])
    n = o = 0.0
    for k in range(3000):                                   # 10 ms at a time
        f, y = (1.2, .95) if k < 2000 else (.4, .83)
        n, o = n + f * .01, o + f * .01 * y
    close(fw, o / n)
    close(tm, (2 * .95 + .83) / 3)


def test_flow_conversion_by_hand():
    close(M.normal_flow(100, 1, 293.15), 100 * 273.15 / 293.15)
    close(M.CN, 101325 / (8.314462618 * 273.15))
    close(M.by_difference(M.YMAX), 1.0)                     # only O2 and Ar left


def test_recovery_two_roads_on_random_plants():
    rng = random.Random(1)
    for _ in range(200):
        f, psi, yp = rng.uniform(5, 50), rng.uniform(.1, .95), rng.uniform(.8, .95)
        p = psi * M.YO * f / yp                             # built molecule by molecule
        w_o, w = M.YO * f - yp * p, f - p
        close(M.recovery(yp, p, f), psi)
        close(M.feed_needed(yp, p, psi), f)
        close(M.waste_purity(yp, psi), w_o / w)
        close(M.recovery_from_analyses(yp, w_o / w), psi)


def test_bed_balance_closes_and_equals_repeated_cycles():
    dn, do, g, yp = .8184, .0663, .3, .93
    f, p, s = M.bed_balance(dn, do, yp, g)
    yn = 1 - yp * (1 + M.RA)
    gross = p / (1 - g)                                     # purge = g * gross
    close(f * M.YN, dn + p * yn + g * gross * yn)
    close(f * M.YO, do + p * yp + g * gross * yp)
    # second road: guess the feed, count the oxygen, correct the guess
    f2 = dn / M.YN
    for _ in range(200):
        p2 = (f2 * M.YO - do) * (1 - g) / yp
        f2 = (dn + p2 / (1 - g) * yn) / M.YN
    close(f, f2, 1e-9)
    close(s, p2 * yp / (f2 * M.YO), 1e-9)


def test_front_against_numerical_integration():
    t_s, tau, t_v, g, t_a = 30, 1.5, 9, .4, 28
    n, h, nit = 200_000, 128 / 200_000, 0.0
    for k in range(n):                                      # from -100 s to t_a
        t = -100 + (k + .5) * h
        nit += h * M.XF / (1 + math.exp(-(t - t_s) / tau))
    y, s = M.front(t_a, t_s, tau, t_v, g)
    close(y, M.YMAX * 19 / (19 + nit), 1e-6)
    close(s, .6 * 19 / 28)


def test_best_cycle_by_search():
    for lam in (.1, .3, .6):
        u = max((k / 1000 for k in range(1, 8000)), key=lambda x: M.fast_cycle(x, lam)[0])
        assert abs(u - M.best_u(lam)) < 1.1e-3


def test_compression_work_by_integrating_v_dp():
    T, r, n = 293.15, 6.4, 100_000
    iso = isen = 0.0
    for k in range(n):
        p = 1 + (r - 1) * (k + .5) / n
        iso += M.R * T / p * (r - 1) / n
        isen += M.R * T * p ** (-1 / 1.4) * (r - 1) / n     # v = v1 (p1/p)^(1/gamma)
    close(iso, M.isothermal(r), 1e-7)
    close(isen, M.isentropic(r), 1e-7)


def test_published_numbers():
    # Weber et al. 2022: 0.2587 kWh/Nm3 O2 for 1 to 6 bar at 20 C, yO2 near 0.21
    assert abs(M.isothermal(6) / M.YO * M.CN / M.KWH - .2587) < .001
    # AirSep brochure: 3.2 kWh per 100 SCF (70 F) and 1.22 kWh per Nm3
    assert abs(3.2 / M.normal_flow(2.83168, 1, 294.261) - 1.22) < .005
    # Sun et al. 2023: 416.6 L O2 per hour and kg, four beds of 40 g
    assert abs(1.2 * 60 * .926 / .16 - 416.6) < .2


def test_least_work_limits():
    a, b = M.least_work()
    close(a, M.R * 293.15 * math.log(1 / M.YO))
    assert a < b < M.isothermal(6.4) / M.YO
    assert M.least_work(.93)[0] < a
    close(M.part_load(1, .3), 1)


def test_bed_losses_by_a_second_solution_and_at_two_selectivities():
    a, b = C.cycle(), M.swing(C.PH)
    for x, y in zip((a["sn"], a["so"], a["vn"], a["vo"]), b):
        close(x, y, 1e-6)
    low = C.cycle(alpha=5.1)
    assert a["vo"] > a["so"] and low["so"] > low["vo"]      # the order is reversed
    assert abs(C.psi(low) - .56) < .005
    for al in (None, 5.1):                                  # pressure lowers recovery at both
        assert C.psi(C.cycle(4, alpha=al)) > C.psi(C.cycle(10, alpha=al)) + .05


def test_slopes_by_small_changes():
    a, b = C.slopes(.93, .138)
    f, h = M.recovery_from_analyses, 1e-6
    close(a, (f(.93, .138 + h) - f(.93, .138 - h)) / (2 * h), 1e-6)
    close(b, (f(.93 + h, .138) - f(.93 - h, .138)) / (2 * h), 1e-6)
