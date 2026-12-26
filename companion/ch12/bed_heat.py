"""Chapter 12: the test column again, with the heat of adsorption (no heat to the wall).

The cells of bed_cells.py with one more balance, for the temperature. Pressure constant, gas
and zeolite at one temperature, k independent of temperature. Chapter 13 builds this balance.

    python companion/ch12/bed_heat.py
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
import bed_waves as b  # noqa: E402

Q_N, Q_O = b.constant("lilsx_n2_heat"), b.constant("lilsx_o2_heat")     # J/mol
C_S = 1000 * b.constant("lilsx_heat_capacity")                          # J/(kg K)
C_G = b.constant("air_nitrogen") * b.constant("cp_nitrogen_298") + (
    1 - b.constant("air_nitrogen")) * b.constant("cp_oxygen_298")       # J/(mol K), O2 + Ar as O2


def loadings(y, T, p=b.P):
    """Equilibrium loadings (mol/kg) at temperature T (K): van 't Hoff for both constants."""
    s = (1 / T - 1 / b.T0) / b.R
    x, o = b.B_N * np.exp(Q_N * s) * p * y, b.B_O * np.exp(Q_O * s) * p * (1 - y)
    return b.QMAX * x / (1 + x + o), b.QMAX * o / (1 + x + o)


def hand_rise(c_s=C_S):
    """Rise of temperature (K) behind the front: heat released there / heat capacity.
    The gas is left out. The loading depends on the rise, so it is found by repetition."""
    q_o1 = b.loadings(0.0)[1]
    rise = 0.0
    for _ in range(200):
        qn, qo = loadings(b.Y_F, b.T0 + rise)
        rise = 0.5 * rise + 0.5 * (Q_N * qn - Q_O * (q_o1 - qo)) / c_s
    return rise, float(qn), float(qo)


def run(k=b.K, u=b.U, c_s=C_S, cells=300, t_end=34.0, heat=1.0):
    """Outlet history of the clean column. heat = 0 gives the bed of constant temperature."""
    dz, R = b.LENGTH / cells, b.R
    y, T = np.zeros(cells), np.full(cells, b.T0)
    qn, qo = np.zeros(cells), np.full(cells, b.loadings(0.0)[1])
    ptot = b.P * b.ATM
    feed = u * ptot / R / b.T0                                  # mol/(m2 s) at the inlet
    dt = min(0.3 * dz * b.EPS / u, 0.5 / (k * (1 + b.RHO * b.slope(0.0) / b.EPS)))
    n = int(t_end / dt) + 1

    def rates(y, T, qn, qo):
        en, eo = loadings(y, T)
        dn, do = k * (en - qn), k * (eo - qo)
        c = ptot / R / T
        # explicit in the gas flow: first without the change of c with T, then with it
        G = np.full(cells + 1, feed)
        dT = np.zeros(cells)
        for _ in range(3):
            G[1:] = feed - np.cumsum(b.RHO * (dn + do) - b.EPS * c / T * dT) * dz
            up = np.concatenate(([b.T0], T[:-1]))
            dT = (heat * b.RHO * (Q_N * dn + Q_O * do) - C_G * G[:-1] * (T - up) / dz) / (
                b.RHO * c_s + b.EPS * c * C_G)
        d = np.diff(np.concatenate(([b.Y_F], y, [y[-1]])))
        a, e = d[:-1], d[1:]
        yf = np.concatenate(([b.Y_F], y))
        with np.errstate(divide="ignore", invalid="ignore"):
            yf[1:] += np.where(a * e > 0, a * e / (a + e), 0.0)
        dy = (-np.diff(G * yf) / dz - b.RHO * dn + y * b.EPS * c / T * dT) / (b.EPS * c)
        return dy, dT, dn, do, G[-1]

    ts, ys, gs, top, fed, left, was = [], [], [], 0.0, 0.0, 0.0, 0.0
    for i in range(n):
        s = (y, T, qn, qo)
        r1 = rates(*s)
        r2 = rates(*(a + dt * r for a, r in zip(s, r1)))
        ts.append(i * dt), ys.append(y[-1]), gs.append(r1[4])
        left += dt * 0.5 * (r1[4] * y[-1] + r2[4] * (y[-1] + dt * r1[0][-1]))
        y, T, qn, qo = (a + dt / 2 * (r + q) for a, r, q in zip(s, r1, r2))
        top = max(top, float(T.max()))
    fed = feed * b.Y_F * dt * n
    held = dz * float(np.sum(b.EPS * ptot / R / T * y + b.RHO * qn))
    ts, ys = np.array(ts), np.array(ys)
    j = int(np.argmax(ys >= b.Y_STOP))
    t_b = float(np.interp(b.Y_STOP, ys[j - 1:j + 1], ts[j - 1:j + 1]))
    return {"t_b": t_b, "rise": top - b.T0, "at": lambda t: float(np.interp(t, ts, ys)),
            "closure": (held + left - fed) / fed}


def main():
    rise, qn, qo = hand_rise()
    c = b.total_c()
    c_hot = c * b.T0 / (b.T0 + rise)
    # speed of the front into the clean bed with the feed flow in mol and the hot loading
    held = b.EPS * c_hot * b.Y_F + b.RHO * qn
    t_hand = b.LENGTH * held / (b.U * c * b.Y_F)
    lag = b.Front().t_st - b.Front().t_break()
    r = run()
    lines = [
        f"heat of N2 {Q_N / 1000:.2f}, of O2 {Q_O / 1000:.2f} kJ/mol; zeolite {C_S:.0f} J/(kg K); gas {C_G:.1f} J/(mol K)",
        f"hand: rise {rise:.1f} K; q_N {qn:.3f}, q_O {qo:.4f} mol/kg at {b.T0 + rise:.1f} K; c {c_hot:.1f} mol/m3",
        f"  t_st {t_hand:.2f} s, minus {lag:.2f} s: {t_hand - lag:.2f} s",
        f"  first round, loadings at 23 C: {(Q_N * b.Front().qn - Q_O * (b.Front().qo0 - b.Front().qo)) / C_S:.1f} K",
        f"cells, no heat to the wall: rise {r['rise']:.1f} K; t(y=1%) {r['t_b']:.2f} s;"
        f" y at 26 s {r['at'](26.0):.3f}, at 28 s {r['at'](28.0):.3f}; closure {r['closure']:.1e}",
        *[f"  c_s {v}: t(y=1%) {run(c_s=v)['t_b']:.2f} s" for v in (1000, 1200)],
        f"  150 cells: {run(cells=150)['t_b']:.2f} s",
        f"same program without heat: {run(heat=0.0)['t_b']:.2f} s (formula {b.Front().t_break():.2f})",
    ]
    b.save("h_heat", lines)
    return r


if __name__ == "__main__":
    main()
