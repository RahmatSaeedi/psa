"""Hand calculations and second routes for chapter 18."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from ch18 import better as b

RUNS = b.runs()


def test_content_is_the_extended_langmuir_sum():
    P, yn = 6.0, b.YN
    pn, pl = P * yn, P * (b.YO + b.YA)
    s = 1 + b.BN * pn + b.BO * pl
    q = b.QM * (b.BN * pn + b.BO * pl) / s
    assert b.content(P, b.B_AIR, 0) == pytest.approx(q, rel=1e-3)


@pytest.mark.parametrize("PH,PL", [(6, 1), (1.5, 0.4), (4.9, 0.9)])
def test_common_pressure_against_a_root_finder(PH, PL):
    half = (b.content(PH, b.B_AIR) + b.content(PL, b.B_AIR)) / 2
    p = brentq(lambda x: b.content(x, b.B_AIR) - half, PL, PH)
    assert b.pressure(half, b.B_AIR) == pytest.approx(p, rel=1e-9)
    assert p < (PH + PL) / 2                       # curved isotherm


def test_straight_isotherm_gives_the_mean():
    n = lambda P: b.content(P, 1e-7, qm=1e5)       # noqa: E731
    assert b.pressure((n(6) + n(1)) / 2, 1e-7, qm=1e5) == pytest.approx(3.5, rel=1e-5)


@pytest.mark.parametrize("m", [1, 2, 3])
def test_ladder_by_following_the_beds(m):
    """Repeat the cycle until it is steady: a bed gives gas to stored
    partners, whatever the start."""
    B, NH, NL = b.B_AIR, b.content(6, b.B_AIR), b.content(1, b.B_AIR)
    up = [NL] * (m + 1)          # contents of partners before their step
    for _ in range(300):
        n, new = NH, up[:]
        levels = []
        for k in range(m):       # donor meets the partner of step k
            n = (n + up[k]) / 2
            levels.append(n)
        # after the k-th step the partner waits for step k-1
        for k in range(m):
            new[k] = levels[k + 1] if k + 1 < m else NL
        up = new
    got = [b.pressure(x, B) for x in levels]
    assert got == pytest.approx(b.ladder(6, 1, m, B)[1:-1], rel=1e-6)


def test_ratio_of_void_and_surface_gas():
    a, z = 6.0, 1.0
    direct = b.V * (a - z) / (b.content(a, b.B_AIR, 0) - b.content(z, b.B_AIR, 0))
    form = b.V * (1 + b.B_AIR * a) * (1 + b.B_AIR * z) / (b.QM * b.B_AIR)
    assert direct == pytest.approx(form, rel=1e-9)


def test_work_by_integration():
    r, T = 2.533, b.TF
    vdp = quad(lambda p: b.R * T * p**(-1 / 1.4), 1, r)[0]
    assert b.isentropic(r) == pytest.approx(vdp, rel=1e-8)
    assert b.isothermal(r) < b.isentropic(r) < b.lobe(r)
    # area of the rectangle in the P-V picture, 1 bar to r
    V1 = b.R * T / 1e5
    assert b.lobe(r) == pytest.approx(V1 * (r - 1) * 1e5, rel=1e-9)


@pytest.mark.parametrize("PL", [0.3, 0.4, 0.5])
def test_following_pump(PL):
    n = 200000
    P = PL + (np.arange(n) + 0.5) / n * (b.P0 - PL)
    assert b.follow_isothermal(b.P0, PL) == pytest.approx(np.log(b.P0 / P).mean(), rel=1e-6)
    assert b.follow_isentropic(b.P0, PL) == pytest.approx(
        (((b.P0 / P)**b.K - 1) / b.K).mean(), rel=1e-6)
    P = PL + (np.arange(n) + 0.5) / n * (1.14 - PL)
    assert b.follow_isentropic(1.14, PL) == pytest.approx(
        np.maximum((b.P0 / P)**b.K - 1, 0).mean() / b.K, rel=1e-5)


def test_altitude_rule_of_the_isothermal_plant():
    """d(work)/d ln P0 = -(moles of product), exactly, at any pressure."""
    f = 6.0
    w = lambda Pa: f * math.log(1.5 / Pa) + (f - 1) * math.log(Pa / 0.4)   # noqa: E731
    assert w(0.8) - w(1.0) == pytest.approx(-math.log(0.8), rel=1e-9)


def test_energy_of_the_simulator_is_found_again():
    r = RUNS["psa"]
    assert b.psa_energy(r, b.P0) == pytest.approx(r["energy_psa"], rel=0.012)
    v = RUNS["vpsa"]
    two = sum(b.vpsa_energy(v, b.P0)[:2])
    assert two == pytest.approx(v["energy_psa"], rel=0.02)


def test_runs():
    for k, r in RUNS.items():
        assert abs(r["purity"] - 0.93) < (5e-4 if r["steady"] else 1e-3), k
        assert abs(r["waste_check"] - 1) < 0.03, k
        assert r["recovery"] == pytest.approx(0.93 / (b.YO * r["air_ratio"]), rel=2e-3), k


def test_break_even():
    de = 0.4
    tau = b.longest_repair(de)
    assert b.net(de, tau) == pytest.approx(0, abs=1e-12)
    V = b.break_flow(de, tau / 2)
    assert b.net(de, tau / 2) * V * 8760 == pytest.approx(
        b.constant("ch18_fixed_service"), rel=1e-9)


def test_price_of_capital():
    debt, pay = 1.0, b.crf(0.08, 10)
    for _ in range(10):
        debt = debt * 1.08 - pay
    assert debt == pytest.approx(0, abs=1e-12)


@pytest.mark.parametrize("alpha", [0.5, 1, 4])
def test_tank_by_repeating_the_cycle(alpha):
    PH, PL, tank = 6.0, 1.0, 1.0
    for _ in range(400):
        P1 = (PH + alpha * tank) / (1 + alpha)
        tank = (PL + alpha * P1) / (1 + alpha)
    assert (PH - P1) / (PH - PL) == pytest.approx(b.tank_share(alpha), rel=1e-9)


def test_one_train():
    de = 0.4
    one = b.longest_repair(de, 20)
    assert b.net(de, one) == pytest.approx(b.service(20), rel=1e-9)


@pytest.mark.parametrize("beta", [0.0, 0.1])
def test_two_trains_by_counting_states(beta):
    """Add up the chances of all states of two trains, without the formula."""
    x = 0.012

    def both_down(n):
        common, own = beta * n * x, (1 - beta) * n * x
        return common + own * own
    tau = x * b.constant("ch18_machine_mtbf")
    assert b.down_pair(tau, beta) == pytest.approx(
        both_down(3) - both_down(1), rel=1e-12)
    G = b.down_pair(tau, beta) * b.constant("ch18_backup_price")
    assert b.longest_pair(G, beta) == pytest.approx(tau, rel=1e-9)


def test_four_extra_machines():
    G = b.left(0.4, 20, machines=4)
    assert b.left(0.4, 20) - G == pytest.approx(b.service(20), rel=1e-12)
    assert b.longest_pair(G) == pytest.approx(
        b.constant("ch18_machine_mtbf") * math.sqrt(
            G / (8 * b.constant("ch18_backup_price"))), rel=1e-12)


def test_vacuum_cycles_would_lift_the_bed():
    """The recorder of chapter 22 against the largest velocity of the run
    and the lifting velocity of chapter 6 at that pressure."""
    from ch06.gasflow import lift_velocity
    for k, q in b.runs("lift_runs.csv").items():
        step = max(("pressurise", "adsorb", "equalise"), key=lambda s: q[s])
        u, P = q["u_" + step], q["P_" + step] * 1e5
        assert u <= RUNS[k]["u_up"] * 1.001
        assert q[step] == pytest.approx(u / lift_velocity(P), rel=0.12), k
        if k.startswith("vpsa"):
            assert q[step] > 1, k


def test_simulator_lies_between_air_and_oxygen():
    r = RUNS["eq_long"]
    assert r["P_eq_from"] == pytest.approx(r["P_eq_to"], abs=0.01)
    air, ox = (b.pressure((b.content(r["P_high"], B)
                           + b.content(r["P_low"], B)) / 2, B)
               for B in (b.B_AIR, b.BO))
    assert air < r["P_eq_to"] < ox
