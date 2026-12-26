"""Chapter 16: one time step of two cells, with ordinary arithmetic (no matrix routine, no Column).

    python companion/ch16/pencil16.py

The first half second of air in the test column, cut into two cells of 0.5 m. The feed gives
the flow, a valve joins the outlet to a vessel at the pressure of the feed. Upwind faces, one k,
no axial mixing. test_ch16.py compares every number with Column.step.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
from column16 import BED, FLOW, P, REAL, T0, save, table               # noqa: E402
from psa.parameters import CP, R, T_REF                              # noqa: E402

K, DT, N, Y_AIR = 0.7, 0.5, 2, (0.7808, 0.2192)       # argon counted as oxygen
VALVE = 50 * FLOW / P                                 # mol/(s Pa m2)


def step(dt=DT, k=K):
    s, dz = REAL, BED.length / N
    eps = BED.eps_b + (1 - BED.eps_b) * s.eps_p
    rho = (1 - BED.eps_b) * s.pellet_density
    b = [s.b0[i] * math.exp(s.heat[i] / (R * T0)) for i in (0, 1)]
    ct = P / (R * T0)
    a = [s.qmax * b[i] * R * T0 / (1 + b[1] * P) for i in (0, 1)]     # clean bed: all gas is O2
    q_o = a[1] * ct
    f = 1 - math.exp(-k * dt)
    G = [eps + rho * f * a[i] for i in (0, 1)]
    w = [R * T0 * dt / dz / G[i] for i in (0, 1)]
    # what the gas of a cell would be without any flow: unchanged here, because the bed is in equilibrium
    c_o = (eps * ct + rho * f * q_o) / G[1]
    # friction of the face for the start J = 0: only the viscous term of Ergun
    mu = 1.84e-5 * (T0 / 298.15) ** 0.7
    mob = BED.eps_b ** 3 * s.d_p ** 2 / (150 * mu * (1 - BED.eps_b) ** 2)
    g = mob / dz * ct
    slope = math.sqrt(1 - ((0.999 - 0.5) / 0.5) ** 2) / 0.001         # valve near P1 = P2
    v = VALVE * slope
    # cell 1:  (1 + w_o g) P1 - w_o g P2 = R T c_o + (w . y) F ;  the feed brings both gases
    # cell 2:  -w_o g P1 + (1 + w_o g + w_o v) P2 = R T c_o + w_o v P_vessel ; what moves here is O2
    m = w[1] * g
    r1 = R * T0 * c_o + (w[0] * Y_AIR[0] + w[1] * Y_AIR[1]) * FLOW
    r2 = R * T0 * c_o + w[1] * v * P
    d1, d2 = 1 + m, 1 + m + w[1] * v
    P2 = (r2 + m * r1 / d1) / (d2 - m * m / d1)
    P1 = (r1 + m * P2) / d1
    J, Jout = g * (P1 - P2), v * (P2 - P)
    # moles
    c1 = [0 + dt / dz * FLOW * Y_AIR[0], eps * ct + rho * f * q_o + dt / dz * (FLOW * Y_AIR[1] - J)]
    c1 = [c1[i] / G[i] for i in (0, 1)]
    q1 = [f * a[0] * c1[0], q_o + f * (a[1] * c1[1] - q_o)]
    # energy of cell 1: gas in and out is at T0, so only the reaction heat and P V work are left
    th0 = T0 - T_REF
    e0 = eps * ct * (CP[1] * th0 - R * T0) + rho * ((s.cp + CP[1] * q_o) * th0 - s.heat[1] * q_o)
    e0 += dt / dz * th0 * (FLOW * (CP[0] * Y_AIR[0] + CP[1] * Y_AIR[1]) - J * CP[1])
    cap = eps * sum(c1[i] * (CP[i] - R) for i in (0, 1)) + rho * (s.cp + sum(CP[i] * q1[i] for i in (0, 1)))
    th = (e0 + eps * sum(c1) * R * T_REF + rho * sum(s.heat[i] * q1[i] for i in (0, 1))) / cap
    return dict(b=b, mu=mu, A=1 / mob, parts=(eps * sum(c1[i] * (CP[i] - R) for i in (0, 1)), rho * s.cp,
                rho * sum(CP[i] * q1[i] for i in (0, 1))), leaves=J * dt / dz / (eps * ct), eps=eps, rho=rho, ct=ct, a=a, q_o=q_o, f=f, G=G, w=w, g=g, v=v, P1=P1, P2=P2, J=J, Jout=Jout,
                c1=c1, q1=q1, T1=T_REF + th, cap=cap, dz=dz, Co=FLOW / ct * dt / (dz * eps), m=m, r1=r1, r2=r2,
                heat_in=rho * (s.heat[0] * q1[0] + s.heat[1] * (q1[1] - q_o)))


def by_column():
    """The same step made by the simulator."""
    import dataclasses

    from psa import Column, Port
    c = Column(dataclasses.replace(REAL, fixed_k=(K,) * 3), dataclasses.replace(BED, peclet=1e12, conduct=0.0), N, 1, False)
    c.fill(P, (0, 1, 0), T0)
    air = np.array([*Y_AIR, 0.0])
    from psa import physics as ph
    ph.dispersion, keep = (lambda *_: np.zeros(N)), ph.dispersion
    try:
        done, _ = c.step(DT, [Port(0, y=air, T=T0, flow=FLOW), Port(1, P=P, y=np.array([0, 1.0, 0]), T=T0, C=VALVE)])
    finally:
        ph.dispersion = keep
    assert done == DT
    return c


def main():
    r = step()
    kt = np.logspace(-3, 1, 81)
    table("uptake", ["kdt", "clean", "feed"], [(x, *(r["eps"] / (r["eps"] + r["rho"] * (1 - math.exp(-x)) * a)
                                                   for a in (r["a"][0], 0.00909))) for x in kt])
    c = by_column()
    save("pencil", [
        f"eps_t {r['eps']:.4f}, rho_b {r['rho']:.2f} kg/m3, dz {r['dz']} m, dt {DT} s, k {K} 1/s",
        f"c_t {r['ct']:.2f} mol/m3, P {P:.1f} Pa, RT {R * T0:.2f} J/mol, F {FLOW:.3f} mol/(m2 s)",
        f"q_max {REAL.qmax}, b_N {r['b'][0]:.4e}, b_O {r['b'][1]:.4e} 1/Pa, 1 + b_O P {1 + r['b'][1] * P:.4f}",
        f"viscosity {r['mu']:.4e} Pa s, A {r['A']:.1f} Pa s/m2, C_v {VALVE:.6f} mol/(m2 s Pa), g_v/C_v {r['v'] / VALVE:.2f}",
        f"share of the gas that leaves cell 1: {r['leaves']:.3f}",
        "capacity: gas {:.0f}, zeolite {:.0f}, adsorbed gas {:.0f} J/(m3 K)".format(*r['parts']),
        f"a_N {r['a'][0]:.6f}, a_O {r['a'][1]:.6f} m3/kg; q_O start {r['q_o']:.4f} mol/kg",
        f"f {r['f']:.4f}; G_N {r['G'][0]:.4f}, G_O {r['G'][1]:.4f}",
        f"w_N {r['w'][0]:.2f}, w_O {r['w'][1]:.2f} Pa m2 s/mol; g {r['g']:.5f}, valve {r['v']:.5f} mol/(m2 s Pa)",
        f"m {r['m']:.3f}; right sides {r['r1']:.1f}, {r['r2']:.1f} Pa",
        f"P1 - P {r['P1'] - P:.2f} Pa, P2 - P {r['P2'] - P:.2f} Pa",
        f"J {r['J']:.3f}, out {r['Jout']:.3f} mol/(m2 s); feed velocity x dt / (eps dz) {r['Co']:.3f}",
        f"cell 1: c_N {r['c1'][0]:.3f}, c_O {r['c1'][1]:.3f} mol/m3; q_N {r['q1'][0]:.5f}, q_O {r['q1'][1]:.5f} mol/kg",
        f"        N2 fraction {r['c1'][0] / sum(r['c1']):.5f}",
        f"        N2 in gas {r['eps'] * r['c1'][0]:.2f}, on zeolite {r['rho'] * r['q1'][0]:.2f},"
        f" sum {r['eps'] * r['c1'][0] + r['rho'] * r['q1'][0]:.2f} mol/m3; fed {DT / r['dz'] * FLOW * Y_AIR[0]:.2f}",
        f"heat released {r['heat_in'] / 1000:.2f} kJ/m3, capacity {r['cap'] / 1000:.1f} kJ/(m3 K),"
        f" T rise {r['T1'] - T0:.3f} K",
        f"Column.step: P1 - P {c.P[0] * T0 / c.T[0] - P:.2f} at the old T; c_N {c.c[0, 0]:.3f}, c_O {c.c[1, 0]:.3f},"
        f" q_N {c.q[0, 0]:.5f}, T rise {c.T[0] - T0:.3f}, J {c.J[0]:.3f}"])


if __name__ == "__main__":
    main()
