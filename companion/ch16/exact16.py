"""Chapter 16: a front with a known answer, to test the simulator against.

    python companion/ch16/exact16.py

A trace of N2 in O2, constant velocity and temperature, linear equilibrium q* = a c, uptake
dq/dt = k (q* - q), no axial mixing. In the variables X = k rho_b a z / u and
S = k (t - eps_t z / u) the outlet is C(X, S) = P(K_S >= K_X): K_X and K_S are Poisson
numbers with the means X and S. Nothing of the simulator is used to calculate it.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
from column16 import NO_HEAT, save, table                            # noqa: E402
import psa.column as psa_column                                      # noqa: E402
from psa import Bed, Sorbent, breakthrough                           # noqa: E402
from psa import physics as ph                                        # noqa: E402
from psa.parameters import R, T_REF                                  # noqa: E402

# the test case: chosen so that the whole front passes in some minutes
KAPPA, FEED, PRESSURE, LENGTH, TRACE = 0.5, 20.0, 3e5, 1.0, 1e-3


# [start: exact]
def exact(X, S):
    """Outlet / inlet concentration: P(K_S >= K_X), Poisson numbers."""
    if S <= 0:
        return 0.0
    pn, pm = math.exp(-X), math.exp(-S)      # P(K_X = 0), P(K_S = 0)
    below, total = 0.0, 0.0                  # below = P(K_S < n)
    for n in range(int(X + S + 12 * math.sqrt(X + S) + 30)):
        total += pn * (1 - below)
        below += pm
        pn *= X / (n + 1)
        pm *= S / (n + 1)
    return total
# [end: exact]


def normal(X, S):
    """The same probability when both numbers are treated as normal."""
    return 0.5 * math.erfc((X - S) / math.sqrt(2 * (X + S)))


def case():
    """Slope a (m3/kg), velocity u, and the numbers that turn (z, t) into (X, S). All by hand."""
    s, b = Sorbent(cp=NO_HEAT, fixed_k=(KAPPA,) * 3), Bed(length=LENGTH, peclet=1e9, ergun=1e-3)
    bn, bo = ph.affinity(s, T_REF)[:2, 0]
    a = s.qmax * bn * R * T_REF / (1 + bo * PRESSURE)
    u = FEED * R * T_REF / PRESSURE
    eps = b.eps_b + (1 - b.eps_b) * s.eps_p
    rho = (1 - b.eps_b) * s.pellet_density
    return s, b, a, u, eps, rho


def outlet(t):
    _, _, a, u, eps, rho = case()
    return exact(KAPPA * rho * a * LENGTH / u, KAPPA * (t - eps * LENGTH / u))


def simulate(cells, limited=True, t_end=450.0):
    s, b, *_ = case()
    return breakthrough(s, b, FEED, (TRACE, 1 - TRACE, 0), (0, 1, 0), PRESSURE, T=T_REF, t_end=t_end,
                        cells=cells, limited=limited)


def error(cells, limited=True):
    """Mean of |simulated - exact| over the passage of the front."""
    o = simulate(cells, limited)
    t = np.linspace(100, 420, 65)
    return float(np.abs(np.interp(t, o.t, o.y_out[0]) / TRACE - [outlet(x) for x in t]).mean())


def main():
    _, _, a, u, eps, rho = case()
    X = KAPPA * rho * a * LENGTH / u
    t_mean = LENGTH * (eps + rho * a) / u
    bn, bo = ph.affinity(case()[0], T_REF)[:2, 0]
    L = [f"b_N {bn:.4e}, b_O {bo:.4e} 1/Pa at 25 C", f"a {a:.5f} m3/kg, u {u:.4f} m/s, eps_t {eps:.4f}, rho_b {rho:.1f} kg/m3",
         f"X {X:.2f}; gas alone {eps * LENGTH / u:.2f} s; mean arrival {t_mean:.1f} s; "
         f"spread sqrt(2X)/k = {math.sqrt(2 * X) / KAPPA:.1f} s",
         f"hand X=2, S=3: {exact(2, 3):.4f}, normal {normal(2, 3):.4f}",
         f"X, S = X: exact {exact(X, X):.4f}, normal {normal(X, X):.4f}", "",
         f"{'t':>5}{'S':>8}{'exact':>9}{'normal':>9}{'16 cells':>10}{'64 cells':>10}"]
    o16, o64, u64 = simulate(16), simulate(64), simulate(64, False)
    for t in (140, 180, 200, 220, 260, 300):
        S = KAPPA * (t - eps * LENGTH / u)
        L.append(f"{t:5d}{S:8.2f}{outlet(t):9.4f}{normal(X, S):9.4f}{np.interp(t, o16.t, o16.y_out[0]) / TRACE:10.4f}"
                 f"{np.interp(t, o64.t, o64.y_out[0]) / TRACE:10.4f}")
    save("exact", L)
    N = (8, 16, 32, 64, 128)
    e, w = [error(n) for n in N], [error(n, False) for n in N]
    G = ["mean error of the outlet curve, 100 to 420 s", f"{'cells':>6}{'limited':>10}{'ratio':>7}{'upwind':>10}{'ratio':>7}"]
    for i, n in enumerate(N):
        G.append(f"{n:6d}{e[i]:10.5f}" + (f"{e[i - 1] / e[i]:7.2f}" if i else " " * 7)
                 + f"{w[i]:10.5f}" + (f"{w[i - 1] / w[i]:7.2f}" if i else ""))
    psa_column.AIM = 0.1                                  # time steps five times shorter
    G.append(f"64 cells, limited, time step one fifth: {error(64):.5f}")
    psa_column.AIM = 0.5
    save("order", G)
    table("exact", ["t", "exact"], [(t, outlet(t)) for t in range(80, 401, 4)])
    table("points", ["t", "lim", "up"], [(t, np.interp(t, o16.t, o16.y_out[0]) / TRACE, np.interp(
        t, simulate(16, False).t, simulate(16, False).y_out[0]) / TRACE) for t in range(80, 401, 16)])
    table("order", ["n", "lim", "up"], list(zip(N, e, w)))


if __name__ == "__main__":
    main()
