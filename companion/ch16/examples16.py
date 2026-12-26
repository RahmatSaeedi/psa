"""Chapter 16: numbers of the worked examples, exercises and of one sentence of lesson e.

    python companion/ch16/examples16.py
"""
from __future__ import annotations

import math
import os
import sys

import dataclasses

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
from column16 import BED, REAL, T0, run, save                        # noqa: E402
from exact16 import exact                                            # noqa: E402


def purge_step(eps=0.591, rho=631.0, a=0.040, c=30.0, k=0.5, dt=1.0, nu=0.4):
    """Example 1: a cell in equilibrium, swept by pure O2."""
    q, f = a * c, 1 - math.exp(-k * dt)
    G, M = eps + rho * f * a, eps * c + rho * f * a * c
    c1 = (M - nu * eps * c) / G
    return f, G, M, c1, q + f * (a * c1 - q)


def order(t1, t2, t3):
    """Observed order and extrapolated value from three grids, each twice as fine as the one before."""
    p = math.log2((t2 - t1) / (t3 - t2))
    return p, t3 + (t3 - t2) / (2 ** p - 1)


def cooling(k, cells=240):
    """Largest cooling ahead of the front (K) after 10 s, with the rates k of N2 and O2 (None: calculated)."""
    s = REAL if k is None else dataclasses.replace(REAL, fixed_k=(k[0], k[1], k[1]))
    return float(run(s, BED, cells=cells, t_end=10.0).column.T.min() - T0)


def main():
    f, G, M, c1, q1 = purge_step()
    p, t = order(40.0, 43.0, 44.6)
    err = t - 44.6
    X, u, k, eps, L, a, rho = 50.4, 0.1, 0.8, 0.6, 0.5, 0.02, 630.0
    S = 0.0
    while (S - X) / math.sqrt(S + X) < -2:
        S += 1e-4
    save("examples", [
        f"1: f {f:.4f}, G {G:.3f}, M {M:.2f}, c {c1:.2f} mol/m3, q {q1:.4f} mol/kg",
        f"2: p {p:.3f}, extrapolated {t:.2f} s, error at 100 cells {err:.2f} s, cells for 0.2 s {100 * (err / 0.2) ** (1 / p):.0f}",
        f"3: X {k * rho * a * L / u:.1f}, mean {L * (eps + rho * a) / u:.1f} s, spread {math.sqrt(2 * X) / k:.2f} s,"
        f" S {S:.2f}, t {S / k + eps * L / u:.1f} s, exact C there {exact(X, S):.4f}",
        f"exercise: exact(1, 1) {exact(1, 1):.4f}",
        f"cooling ahead of the front after 10 s: k calculated {cooling(None):.2f} K, equal k 0.4 {cooling((0.4, 0.4)):.2f} K,"
        f" k_N 0.7 and k_O 0.3 {cooling((0.7, 0.3)):.2f} K, k_N 0.3 and k_O 3 {cooling((0.3, 3.0)):.2f} K (240 cells);"
        f" k calculated, 60 cells {cooling(None, 60):.2f} K",
        "sign of the heat reversed in the energy balance: t(1 %) " + f"{reversed_heat():.2f} s"])


def reversed_heat():
    import faults16
    from column16 import time_of
    m = faults16.mutant(dict(faults16.FAULTS)["sign of the heat reversed"])
    keep, faults16.bt.Column = faults16.bt.Column, m.Column
    old, faults16.bt.Port = faults16.bt.Port, m.Port
    try:
        return time_of(run(cells=60, t_end=45.0))
    finally:
        faults16.bt.Column, faults16.bt.Port = keep, old


if __name__ == "__main__":
    main()
