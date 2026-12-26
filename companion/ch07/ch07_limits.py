"""Chapter 7, numbers added after the reviews: where the simple rules stop. Largest explicit
step in a chain of cells, explicit steps in the zeolite bed, refinement of cells and step one
at a time, and the pressure rise with the complete Ergun relation and with adsorption.

    python companion/ch07/ch07_limits.py
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from bed import B, EPS, H0, K, QM, R, RHO, T, crossing, loading, run_bed  # noqa: E402
from balances import save  # noqa: E402
from bookdata import constant, write_output  # noqa: E402
from front import arrival, rate, spread_front  # noqa: E402


def chain(n, courant, steps, face="upwind", w=0.0):
    """Largest |c| met in explicit steps; the inlet concentration is 1. w = D_ax dt / dz^2."""
    c, top = np.zeros(n), 0.0
    for _ in range(steps):
        c = c + courant * rate(c, 1.0, 1.0, w / courant, face)
        top = max(top, float(np.abs(c).max()))
    return top, float(np.abs(c).max())


def explicit_bed(n, length, u, c_feed, dt, steps):
    """Zeolite bed with explicit steps; smallest and largest concentration of every step."""
    dz, c, q, low, high = length / n, np.zeros(n), np.zeros(n), [], []
    for _ in range(steps):
        up = np.concatenate(([c_feed], c[:-1]))
        r = K * (loading(c) - q)
        c, q = c + dt * (u * (up - c) / dz - RHO * r) / EPS, q + dt * r
        low.append(float(c.min()))
        high.append(float(np.abs(c).max()))
    return low, high


def rise_time(jump, second=True, slope=None, share=0.86, n=60, P0=1e5):
    """Seconds until the closed end has `share` of the rise. u from a u + b u^2 = -dP/dz;
    slope(P) = d q*/dP adds the gas that the adsorbent takes (instant equilibrium)."""
    L, d, mu = constant("front_bed_length"), constant("front_bead_diameter"), constant("example_gas_viscosity")
    M, dz = constant("air_molar_mass"), L / n
    M = M / 1000 if M > 1 else M
    a = 150 * mu * (1 - EPS) ** 2 / (EPS ** 3 * d ** 2)
    P1 = P0 + jump

    def f(_, x):
        p = P0 + jump * x
        left = np.concatenate(([P1], p))
        right = np.concatenate((p, p[-1:]))
        width = np.full(n + 1, dz)
        width[0] = dz / 2
        g = (left - right) / width                     # -dP/dz at every face
        face = (left + right) / 2
        b = 1.75 * (1 - EPS) / (EPS ** 3 * d) * face * M / (R * T) if second else 0.0
        u = 2 * g / (a + np.sqrt(a * a + 4 * b * np.abs(g)))
        flux = u * face                                # u c RT
        room = EPS + (RHO * R * T * slope(p) if slope else 0.0)
        return (flux[:-1] - flux[1:]) / dz / room / jump
    band = np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)
    s = solve_ivp(f, (0, 60), np.zeros(n), method="BDF", rtol=1e-6, atol=1e-8, jac_sparsity=band,
                  events=_reach(share))
    return float(s.t_events[0][0])


def _reach(share):
    def event(_, x):
        return x[-1] - share
    event.terminal = True
    return event


def slope_pressure(p):
    """d q*/dP (mol/(kg Pa)) of the Langmuir isotherm for pure nitrogen."""
    c = p / (R * T)
    return QM * B / (1 + B * c) ** 2 / (R * T)


def main() -> None:
    lines = ["100 cells, explicit upwind: factor of an alternating deviation 1 - 2 Co"]
    for co in (0.5, 1.0, 1.2):
        top, end = chain(100, co, 400)
        lines.append(f"  Co {co:3.1f}: factor {1 - 2 * co:5.2f}; largest |c| {top:9.3g}; after 400 steps {end:9.3g}")
    lines.append("100 cells, explicit, van Leer face value")
    for co in (0.25, 0.5, 0.6, 0.8):
        lines.append(f"  Co {co:4.2f}: largest c {chain(100, co, int(60 / co), 'limited')[0]:8.3f}")
    a, b = 0.1 / 0.01, 2 * 1.01e-4 / 0.01 ** 2         # v/dz and 2 D_ax/dz^2 of 100 cells, 1/s
    lines.append(f"with D_ax: v/dz = {a:.2f}, 2 D_ax/dz2 = {b:.2f} 1/s; limit {1 / (a + b):.3f} s")
    for f in (1.0, 1.2):
        dt = f / (a + b)
        lines.append(f"  step {f:.1f} x limit: largest |c| {chain(100, a * dt, 400, w=b * dt / 2)[0]:9.3g}")
    write_output(__file__, "z_courant", lines)

    L, v = constant("front_bed_length"), constant("front_interstitial_velocity")
    u, cf = EPS * v, constant("example_feed_n2_pressure") * 101325 / (R * T)
    lines = [f"zeolite bed, explicit, feed {cf:.2f} mol/m3, step 0.1 s = {0.1 * K * (1 + RHO * H0 / EPS):.0f} x tau_f"]
    for n in (10, 100):
        low, high = explicit_bed(n, L, u, cf, 0.1, 600)
        first = next(i for i, x in enumerate(low) if x < 0) + 1
        lines.append(f"  {n:3d} cells: negative in step {first}; largest in 60 s"
                     f" {max(high):.1e}, {max(high) / cf:.0e} x feed")
    write_output(__file__, "z_explicit_bed", lines)

    lines, t1 = ["1 % time (s) of the zeolite bed", "   N    dt = 1.0   0.5     0.25"], {}
    for n, steps in ((50, (.5,)), (100, (1, .5, .25)), (200, (.5, .25)), (400, (.5,))):
        for dt in steps:
            t, y, *_ = run_bed(n, L, u, cf, dt, 600)
            t1[n, dt] = crossing(t, y / cf, .01)
        lines.append(f"{n:4d}  " + " ".join(f"{t1[n, d]:8.2f}" if (n, d) in t1 else "       -" for d in (1, .5, .25)))
    d = [t1[50 * 2 ** (k + 1), .5] - t1[50 * 2 ** k, .5] for k in range(3)]
    lines += [f"successive differences at 0.5 s: {d[0]:.1f} {d[1]:.1f} {d[2]:.1f}; ratios {d[0] / d[1]:.2f} {d[1] / d[2]:.2f}",
              f"cells only: 2 t200 - t100 = {2 * t1[200, .5] - t1[100, .5]:.1f};"
              f" 2 t400 - t200 = {2 * t1[400, .5] - t1[200, .5]:.1f}",
              f"step, 100 cells: 1 to 0.5 {t1[100, .5] - t1[100, 1]:.2f}; 0.5 to 0.25 {t1[100, .25] - t1[100, .5]:.2f}",
              f"both removed: {2 * t1[400, .5] - t1[200, .5] + 2 * (t1[100, .25] - t1[100, .5]):.1f}"]
    write_output(__file__, "z_refine", lines)

    D = 1.01e-4
    est = [arrival(lambda t, k=k: spread_front(L, t, v, v * L / 2 / k), .01, L / v) for k in (10, 100, 500, 1000)]
    alt = arrival(lambda t: spread_front(L, t, v, (0.45 + 0.55 * EPS) * 2e-5 + 0.5 * v * 0.0017), .01, L / v)
    ref = arrival(lambda t: spread_front(L, t, v, D), .01, L / v)
    write_output(__file__, "z_estimate", [
        "formula, D = D_num, N = 10, 100, 500, 1000: " + " ".join(f"{x:.2f}" for x in est),
        f"0.8 D_m is {1.6e-5 / D:.3f} of D_ax; with 0.45 + 0.55 eps {alt:.3f} s, not {ref:.3f}"])

    # Newton's method in the first cell (1 cm) with a step of 10 s, for the figure
    dt, lam, up = 10.0, u * 10.0 / 0.01, 20.0
    k = RHO * K * dt / (1 + K * dt)
    g = lambda c: EPS * c - lam * (up - c) + k * loading(c)                         # noqa: E731
    dg = lambda c: EPS + lam + k * QM * B / (1 + B * c) ** 2                        # noqa: E731
    lines, c = [f"first cell, step 10 s: lambda = {lam:.0f}, rho_b beta = {k:.1f}"], 0.0
    for j in range(4):
        lines.append(f"  pass {j}: c = {c:.3f}, g = {g(c):.2f}, g' = {dg(c):.2f}")
        c -= g(c) / dg(c)
    write_output(__file__, "z_newton", lines)
    c1 = -g(0) / dg(0)
    save("ch07-newton.csv", ["c", "g", "a", "b"],
         [(x, g(x), g(0) + dg(0) * x, g(c1) + dg(c1) * (x - c1)) for x in np.linspace(0, 18, 73)])

    mu, dp = constant("example_gas_viscosity"), constant("front_bead_diameter")
    M = constant("air_molar_mass")
    rho = 1e5 * (M / 1000 if M > 1 else M) / (R * T)
    u10 = 0.1 * 150 * (1 - EPS) * mu / (1.75 * rho * dp)
    perm = dp ** 2 * EPS ** 3 / (150 * (1 - EPS) ** 2)
    room = 1 + RHO * R * T * slope_pressure(1e5) / EPS
    lines = [f"gas density {rho:.3f} kg/m3; term 2 = 10 % of term 1 at u = {u10:.3f} m/s",
             "time until the closed end has 86 % of the rise (ms), from 1 bar",
             "  jump      first term only   complete Ergun"]
    for j in (1e2, 1e4, 1e5, 5e5):
        lines.append(f"  {j / 1e5:5.3f} bar {1000 * rise_time(j, False):10.1f} {1000 * rise_time(j):16.1f}")
    lines += [f"storage, pure N2 at 1 bar: {room:.1f} x void fraction; at zero pressure {1 + RHO * H0 / EPS:.1f}",
              f"  0.001 bar, complete Ergun, with adsorption: {rise_time(1e2, True, slope_pressure):.2f} s",
              f"  hand: L^2/D_P x storage = {mu * EPS / perm / 1e5 * room:.2f} s"]
    write_output(__file__, "z_pressure", lines)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"{time.time() - t0:.0f} s")
