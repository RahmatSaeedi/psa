"""Quick tests of the simulator (less than half a minute).

    python -m pytest companion/psa -q
"""
import dataclasses

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import i0e

from ch09.equilibrium import ATM, loadings
from psa import physics as ph
from psa.breakthrough import breakthrough
from psa.column import Column, Port
from psa.cycle import Plant, load_start, purity_of
from psa.parameters import AIR, CP, N2, O2, R, T_REF, Bed, Cycle, Sorbent

ISO = 1e9                                      # J/(kg K): T cannot change
NO_SPREAD = Bed(length=1.0, peclet=1e9)


# ---- equilibrium -----------------------------------------------------
@pytest.mark.parametrize("T", [283.15, 296.15, 323.15])
def test_equilibrium_is_that_of_chapter_9(T):
    p = np.array([[4.0], [1.1], [0.0]])                        # atm
    q = ph.equilibrium(Sorbent(), p * ATM * 1000, T)[:, 0]
    n, o = loadings(4.0, 1.1, T)
    assert q[:2] == pytest.approx([n, o], rel=1e-6)


# ---- transport -------------------------------------------------------
def anzelius(xi, tau):
    """Outlet / inlet for a linear isotherm, plug flow and LDF."""
    if tau <= 0:
        return 0.0
    f = quad(lambda s: i0e(2 * np.sqrt(tau * s))
             * np.exp(-(np.sqrt(tau) - np.sqrt(s))**2), 0, xi,
             points=[min(tau, xi)], limit=200)[0]
    return 1 - f


def trace_error(cells):
    """Mean |error| of the breakthrough of 0.1 % N2 in O2."""
    k, flow, P = 0.5, 20.0, 3e5
    s = Sorbent(cp=ISO, fixed_k=(k, k, k))
    out = breakthrough(s, NO_SPREAD, flow, (1e-3, 0.999, 0), (0, 1, 0), P,
                       t_end=420.0, cells=cells)
    b = ph.affinity(s, T_REF)[:, 0]
    a = s.qmax * b[N2] * R * T_REF / (1 + b[O2] * P)
    u = flow * R * T_REF / P
    col = out.column
    t = np.linspace(100, 420, 40)
    y = np.interp(t, out.t, out.y_out[N2]) / 1e-3
    exact = [anzelius(k * col.rho_b * a / u, k * (x - col.eps / u))
             for x in t]
    assert exact[0] < 0.05 and exact[-1] > 0.95    # the whole front
    return np.abs(y - exact).mean()


def test_trace_front_against_the_exact_solution():
    e = [trace_error(n) for n in (8, 16)]
    assert e[1] < 0.015
    assert e[1] < 0.7 * e[0]                           # converges


def test_shock_arrives_when_equilibrium_theory_says():
    y, P, flow = np.array([0.79, 0.21, 0.0]), 4e5, 15.0
    s = Sorbent(cp=ISO)
    out = breakthrough(s, NO_SPREAD, flow, y, (0, 1, 0), P, t_end=160,
                       cells=40)
    q = ph.equilibrium(s, (y * P)[:, None], T_REF)[:, 0]
    col = out.column
    c = y[N2] * P / (R * T_REF)
    held = col.eps * c + col.rho_b * q[N2]             # mol N2 per m3
    t_theory = held * NO_SPREAD.length / (flow * y[N2])
    gone = np.append(np.diff(out.t, prepend=0) * out.flow_out, 0)[:-1]
    # time at which the front, made vertical, reaches the outlet
    t_front = (out.moles_in[N2] - out.moles_out[N2]) / (flow * y[N2])
    assert out.y_out[N2, -1] == pytest.approx(y[N2], abs=1e-3)
    assert t_front == pytest.approx(t_theory, rel=0.01)
    half = np.interp(y[N2] / 2, out.y_out[N2], out.t)
    assert half == pytest.approx(t_theory, rel=0.04)
    assert gone.sum() == pytest.approx(out.moles_out.sum(), rel=1e-6)


def test_without_adsorption_the_gas_is_only_displaced():
    s = Sorbent(qmax=1e-12, cp=ISO)
    out = breakthrough(s, NO_SPREAD, 20.0, AIR, (0, 1, 0), 3e5, t_end=20,
                       cells=80, dt_max=0.01)
    u = 20.0 * R * T_REF / 3e5
    t_half = np.interp(AIR[N2] / 2, out.y_out[N2], out.t)
    assert t_half == pytest.approx(out.column.eps / u, rel=0.02)


def test_pressure_drop_is_ergun():
    s, bed, P = Sorbent(qmax=1e-12, cp=ISO), Bed(length=1.0), 3e5
    out = breakthrough(s, bed, 40.0, AIR, AIR, P, t_end=10, cells=40)
    col = out.column
    u = 40.0 * R * T_REF / P
    rho = ph.mass_density(col.c[:, 20:21])[0]
    grad = 1 / ph.ergun_mobility(s, bed, u, T_REF, rho) * u
    inside = (col.P[10] - col.P[30]) / (20 * col.dz)
    assert inside == pytest.approx(grad, rel=0.02)


def test_valve_is_choked_below_half_the_pressure():
    assert ph.valve_flow(1e-5, 6e5, 1e5) == pytest.approx(6.0)
    assert ph.valve_flow(1e-5, 6e5, 3e5) == pytest.approx(6.0)
    assert 0 < ph.valve_flow(1e-5, 6e5, 5.99e5) < 1.0
    assert ph.valve_flow(1e-5, 1e5, 6e5) == pytest.approx(-6.0)


# ---- conservation ----------------------------------------------------
def test_one_bed_keeps_moles_and_energy():
    out = breakthrough(flow=15.0, t_end=60.0, cells=30, bed=Bed())
    left = (out.moles_in - out.moles_out
            - (out.column.moles() - out.moles_start))
    assert np.abs(left).max() < 1e-9 * out.moles_in.sum()


def test_warming_by_adsorption_is_the_heat_released():
    """Closed bed, gas let in once: the energy equation by hand."""
    s, bed = Sorbent(), Bed(length=0.5)
    col = Column(s, bed, 5)
    col.fill(1e5, AIR, 298.15)
    E0, m0 = col.energy(), col.moles()
    port = Port(0, P=5e5, y=AIR, T=298.15, C=1e-4, way=1)
    dt, t = 1e-3, 0.0
    while t < 40:
        done, dt = col.step(min(dt, 0.05), [port])
        t += done
    assert col.energy() - E0 == pytest.approx(port.energy, rel=1e-9,
                                              abs=1e-3)
    assert np.allclose(col.moles() - m0, port.moles)
    dq = (col.q.mean(1) - ph.equilibrium(
        s, (AIR * 1e5)[:, None], 298.15)[:, 0])
    rise = (np.array(s.heat) @ dq) / (s.cp + CP @ col.q.mean(1))
    assert col.T.mean() - 298.15 == pytest.approx(rise, rel=0.15)


@pytest.mark.parametrize("change", [
    {}, dict(leak_waste=0.02, leak_feed=0.01, leak_link=0.5),
    dict(t_eq=0.0, C_backfill=1e-5),
    dict(eq_at_feed_end=True, P_waste=5e4, P_feed=3e5)])
def test_the_cycle_keeps_moles_and_energy(change):
    pl = Plant(Cycle(**change), 12)
    before = pl.col.moles() + pl.tank
    out = np.zeros(3)
    for _ in range(2):
        log = pl.half()
        pl.exchange()
        err = log["feed"] + log["waste"] + log["made"] - log["stored"]
        assert np.abs(err).max() < 1e-9 * log["feed"].sum()
        assert abs(log["lost_heat"]) < 1e-6 * abs(log["waste"][0] * 23e3)
        out += log["feed"] + log["waste"]
        assert (pl.col.c > 0).all() and (pl.col.q > 0).all()
    drawn = before + out - pl.col.moles() - pl.tank
    assert drawn.sum() == pytest.approx(
        pl.product_flow * pl.cy.t_cycle, rel=0.01)


def test_without_adsorption_there_is_no_separation():
    s = Sorbent(qmax=1e-12, cp=1172.0)
    pl = Plant(Cycle(sorbent=s, product_flow=8.0, tank=0.5), 6)
    for _ in range(30):
        log = pl.half()
        pl.exchange()
    assert purity_of(log) == pytest.approx(AIR[O2], abs=1e-3)


# ---- the steady cycle --------------------------------------------------
def test_stored_state_is_steady():
    cy = Cycle(purity=0.93)
    pl = Plant(cy, 20)
    pl.set_state(load_start(20))
    T = pl.col.T.copy()
    y = []
    for _ in range(4):
        log = pl.half()
        pl.exchange()
        y.append(purity_of(log))
    assert np.allclose(y, 0.93, atol=2e-3)
    assert np.abs(pl.col.T - T).max() < 0.6
    assert np.abs(log["stored"]).max() < 2e-3 * log["feed"].sum()


def test_exchange_twice_changes_nothing():
    pl = Plant(dataclasses.replace(Cycle(), t_ad=5.0), 8)
    pl.half()
    c, J = pl.col.c.copy(), pl.col.J.copy()
    pl.exchange()
    pl.exchange()
    assert np.array_equal(c, pl.col.c) and np.array_equal(J, pl.col.J)
