"""Chapter 7, lessons h and i: gas and solid exchange nitrogen. One cell with a fast and a
slow time scale, implicit steps for a whole bed, and the closure of the mass balance.

    python companion/ch07/bed.py
"""
from __future__ import annotations

import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from balances import save  # noqa: E402
from bookdata import constant, write_output  # noqa: E402

T = 296.15
R = constant("gas_constant")
QM = constant("lilsx_saturation")                                         # mol/kg
B = constant("lilsx_n2_b0") * 101.325 * math.exp(constant("lilsx_n2_heat") / (R * T)) * R * T / 101325   # m3/mol
EPS, RHO = constant("example_bed_void"), constant("example_bed_density")
K = constant("example_ldf_rate")
H0 = QM * B                                                               # m3/kg, slope at zero concentration


def loading(c):
    """Langmuir loading (mol/kg) at the gas concentration c (mol/m3)."""
    return QM * B * c / (1 + B * c)


def slope(c):
    return QM * B / (1 + B * c) ** 2


# [start: cell]
def solve_cell(c_up, c_old, q_old, s, k_dt):
    """New c and q of one cell: implicit Euler, Newton. s = u dt / dz."""
    a = RHO * k_dt / (1 + k_dt)
    c = c_old
    for _ in range(50):
        g = EPS * (c - c_old) - s * (c_up - c) + a * (loading(c) - q_old)
        step = g / (EPS + s + a * slope(c))
        c = max(c - step, 0.0)
        if abs(step) < 1e-12 * (1 + c):
            break
    return c, (q_old + k_dt * loading(c)) / (1 + k_dt)
# [end: cell]


def run_bed(n, length, u, c_feed, dt, t_end, k=K):
    """March the bed; return times, outlet, profiles and the closure error."""
    dz, m = length / n, round(t_end / dt)
    c, q, out, gone = np.zeros(n), np.zeros(n), [0.0], 0.0
    for _ in range(m):
        up = c_feed
        for i in range(n):
            up, q[i] = solve_cell(up, c[i], q[i], u * dt / dz, k * dt)
            c[i] = up
        gone += u * c[-1] * dt
        out.append(c[-1])
    held = ((EPS * c + RHO * q) * dz).sum()
    fed = u * c_feed * m * dt
    return np.arange(m + 1) * dt, np.array(out), c, q, (fed - gone - held) / fed


def run_equilibrium(n, length, u, c_feed, dt, t_end, conservative):
    """Gas and solid always in equilibrium. The lossy form freezes the slope q'(c_old)."""
    dz, m = length / n, round(t_end / dt)
    s, c, gone = u * dt / dz, np.zeros(n), 0.0
    for _ in range(m):
        up = c_feed
        for i in range(n):
            if conservative:
                x = c[i]
                for _ in range(50):
                    g = EPS * (x - c[i]) + RHO * (loading(x) - loading(c[i])) - s * (up - x)
                    d = g / (EPS + RHO * slope(x) + s)
                    x = max(x - d, 0.0)
                    if abs(d) < 1e-12 * (1 + x):
                        break
            else:
                cap = EPS + RHO * slope(c[i])
                x = (cap * c[i] + s * up) / (cap + s)
            up = c[i] = x
        gone += u * c[-1] * dt
    held = ((EPS * c + RHO * loading(c)) * dz).sum()
    fed = u * c_feed * m * dt
    return c.copy(), (fed - gone - held) / fed


def crossing(t, y, level):
    return float(np.interp(level, y, t))


def main() -> None:
    per_atm = 101325 / (R * T)
    H = QM * B
    fast = K * (1 + RHO * H / EPS)
    dz0, v = 0.01, constant("front_interstitial_velocity")
    write_output(__file__, "h_scales", [
        f"1 atm at 23 C = {per_atm:.2f} mol/m3; B = {B:.5f} m3/mol",
        f"slope of the loading at zero concentration: H = {H:.5f} m3/kg",
        f"rho_b H / eps = {RHO * H / EPS:.1f}; k = {K} 1/s: fast rate = {fast:.0f} 1/s, time {1000 / fast:.2f} ms",
        f"share of nitrogen in the gas at equilibrium: 1/{1 + RHO * H / EPS:.1f}",
        f"explicit limit 2/rate = {2000 / fast:.2f} ms; residence time of a 1 cm cell = {dz0 / v * 1000:.0f} ms",
        f"explicit steps for 600 s: {600 * fast / 2:.0f}; implicit with 0.5 s: 1200",
    ])

    # one closed cell: c0 = 20 mol/m3, empty solid
    c0 = 20.0
    ceq = c0 / (1 + RHO * H / EPS)
    lines = [f"closed cell, linear loading, c0 = {c0}: equilibrium c = {ceq:.4f}"]
    for dt in (0.001, 0.0025, 0.1):
        ce, qe, ci, qi, row_e, row_i = c0, 0.0, c0, 0.0, [], []
        for _ in range(6):
            r = K * (H * ce - qe)
            ce, qe = ce - RHO * r * dt / EPS, qe + r * dt
            a = RHO * K * dt / (1 + K * dt)
            new = (EPS * ci + a * qi) / (EPS + a * H)
            ci, qi = new, (qi + K * dt * H * new) / (1 + K * dt)
            row_e.append(ce)
            row_i.append(ci)
        lines += [f"dt {1000 * dt:5.1f} ms explicit " + " ".join(f"{x:.4g}" for x in row_e),
                  "            implicit " + " ".join(f"{x:.4g}" for x in row_i)]
    write_output(__file__, "h_cell", lines)
    ce, qe, ci, qi, rows, dt = c0, 0.0, c0, 0.0, [(0, 1, 1)], 0.0025
    for j in range(1, 7):
        r = K * (H * ce - qe)
        ce, qe = ce - RHO * r * dt / EPS, qe + r * dt
        a = RHO * K * dt / (1 + K * dt)
        ci = (EPS * ci + a * qi) / (EPS + a * H)
        qi = (qi + K * dt * H * ci) / (1 + K * dt)
        rows.append((2.5 * j, ce / c0, ci / c0))
    save("ch07-stiff.csv", ["t", "e", "i"], rows)
    save("ch07-stiff-exact.csv", ["t", "x"], [(j / 10, (ceq + (c0 - ceq) * math.exp(-fast * j / 1e4)) / c0)
                                              for j in range(151)])

    L, u, pf = constant("front_bed_length"), EPS * v, constant("example_feed_n2_pressure")
    cf = pf * per_atm
    held = L * (EPS * cf + RHO * loading(cf))
    ts = held / (u * cf)
    lines = [f"feed {pf} atm = {cf:.2f} mol/m3; q* = {loading(cf):.4f} mol/kg; u = {u:.3f} m/s",
             f"gas {EPS * cf * L:.2f} + solid {RHO * loading(cf) * L:.1f} mol/m2; fed per second {u * cf:.4f}",
             f"time from the overall balance: {ts:.0f} s; without adsorption {L / v:.0f} s",
             "   N   dt   t(1 %)  t(5 %)  t(50 %)  closure error"]
    for n, dt in ((10, 1.0), (20, 1.0), (100, 1.0), (50, 0.5), (100, 0.5), (200, 0.5), (400, 0.5)):
        t, y, c, q, err = run_bed(n, L, u, cf, dt, 900)
        y = y / cf
        lines.append(f"{n:4d} {dt:4.1f} {crossing(t, y, .01):8.1f} {crossing(t, y, .05):8.1f}"
                     f" {crossing(t, y, .5):8.1f} {err:12.1e}")
        if n in (10, 100) and dt == 1.0:
            save(f"ch07-bed-{n}.csv", ["t", "y"], zip(t[::5], y[::5]))
    write_output(__file__, "i_bed", lines)

    lines = [" dt    lossy closure   conservative closure   (100 cells, 300 s, equilibrium)"]
    for dt in (10.0, 5.0, 1.0, 0.1):
        a, ea = run_equilibrium(100, L, u, cf, dt, 300, False)
        b, eb = run_equilibrium(100, L, u, cf, dt, 300, True)
        z = (np.arange(100) + .5) * L / 100
        lines.append(f"{dt:5.1f} {100 * ea:8.2f} % {eb:18.1e}   front at {np.interp(-.5 * cf, -a, z):.3f} and"
                     f" {np.interp(-.5 * cf, -b, z):.3f} m")
        if dt == 5.0:
            save("ch07-closure.csv", ["z", "l", "c"], zip(z, a / cf, b / cf))
    lines.append(f"position from the overall balance at 300 s: {300 / ts:.3f} m")
    write_output(__file__, "i_closure", lines)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"{time.time() - t0:.0f} s")
