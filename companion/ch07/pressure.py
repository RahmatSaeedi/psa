"""Chapter 7, lesson i: pressure along a bed. The flow follows from the pressure differences,
so all cells are solved together: a tridiagonal system.

    python companion/ch07/pressure.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from balances import save  # noqa: E402
from bookdata import constant, write_output  # noqa: E402


# [start: tridiagonal]
def tridiagonal(low, dia, up, rhs):
    """Solve low[i] x[i-1] + dia[i] x[i] + up[i] x[i+1] = rhs[i]."""
    d, r, n = list(map(float, dia)), list(map(float, rhs)), len(rhs)
    for i in range(1, n):                              # remove x[i-1]
        m = low[i] / d[i - 1]
        d[i] -= m * up[i - 1]
        r[i] -= m * r[i - 1]
    x = [0.0] * n
    x[-1] = r[-1] / d[-1]
    for i in range(n - 2, -1, -1):                     # back from the last
        x[i] = (r[i] - up[i] * x[i + 1]) / d[i]
    return x
# [end: tridiagonal]


def step(p, w, p_in):
    """Implicit step; left end open to p_in, right end closed."""
    n = len(p)
    dia, rhs = [1 + 2 * w] * n, list(p)
    dia[-1] = 1 + w
    rhs[0] += w * p_in
    return tridiagonal([-w] * n, dia, [-w] * n, rhs)


def main() -> None:
    e, d, mu = constant("example_bed_void"), constant("front_bead_diameter"), constant("example_gas_viscosity")
    L, n = constant("front_bed_length"), 50
    perm = d ** 2 * e ** 3 / (150 * (1 - e) ** 2)
    P = 1e5
    DP = perm * P / (mu * e)
    dz = L / n
    x = step([1, 1, 1], 1.0, 2.0)
    write_output(__file__, "i_pressure", [
        f"permeability {perm:.3e} m2; D_P = {DP:.1f} m2/s at 1 bar; L^2/D_P = {1000 * L * L / DP:.1f} ms",
        f"cell 2 cm: explicit limit dz^2/(2 D_P) = {1e6 * dz * dz / 2 / DP:.2f} microseconds",
        f"cell 1 cm: {1e6 * 1e-4 / 2 / DP:.2f} microseconds",
        f"pressure difference for u = 0.04 m/s: {0.04 * L * mu / perm:.0f} Pa",
        "three cells, w = 1: " + " ".join(f"{y:.4f}" for y in x),
        f"gain {sum(x) - 3:.4f} = inflow {2 - x[0]:.4f}",
    ])
    dt, p, rows = 5e-4, [0.0] * n, {}
    for k in range(1, 81):                             # rise as a share of the final rise
        p = step(p, DP * dt / dz ** 2, 1.0)
        rows[k] = p
    z = (np.arange(n) + .5) * dz
    save("ch07-pressure.csv", ["z", "a", "b", "c"], zip(z, rows[2], rows[10], rows[40]))
    write_output(__file__, "i_rise", [f"t = {k * dt * 1000:4.0f} ms: last cell {rows[k][-1]:.3f} of the final rise"
                                      for k in (2, 10, 20, 40, 80)])


if __name__ == "__main__":
    main()
