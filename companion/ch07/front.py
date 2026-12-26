"""Chapter 7, lessons e to g: a nitrogen front in a bed that adsorbs nothing. Finite volumes
with three choices of the face value, the exact answer for N cells, numerical diffusion.

    python companion/ch07/front.py
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erfc, gammainc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from balances import save  # noqa: E402
from bookdata import constant, publish, write_output  # noqa: E402


# [start: cells]
def rate(c, v, dz, disp=0.0, face="upwind", inlet=1.0):
    """dc/dt of every cell: (flux in - flux out) / cell length."""
    left = np.concatenate(([inlet], c))                # value upstream of each face
    right = np.concatenate((c, c[-1:]))                # value downstream of each face
    value = left.copy()                                # upwind: the upstream value
    if face == "central":
        value[1:-1] = (left[1:-1] + right[1:-1]) / 2
    elif face == "limited":                            # van Leer
        back = np.diff(np.concatenate(([inlet], left)))
        ahead = right - left
        same = back * ahead > 0
        value[same] += (back * ahead)[same] / (back + ahead)[same]
    flux = v * value - disp * (right - left) / dz
    flux[0] = v * inlet
    return (flux[:-1] - flux[1:]) / dz
# [end: cells]


def run(n, length, v, t_end, disp=0.0, face="upwind", times=None):
    """Gas concentration (inlet = 1) of every cell at the requested times."""
    dz = length / n
    s = solve_ivp(lambda t, c: rate(c, v, dz, disp, face), (0, t_end), np.zeros(n),
                  t_eval=times, rtol=1e-7, atol=1e-9, method="RK45")
    return s.t, s.y


def tanks(t, n, t_mean):
    """Exact outlet of n equal well-mixed tanks in series (step at the inlet)."""
    return gammainc(n, n * t / t_mean)


def spread_front(z, t, v, disp):
    """Front that travels with v and spreads with the coefficient disp."""
    return 0.5 * erfc((z - v * t) / (2 * np.sqrt(disp * t)))


def arrival(outlet, share, t_mean):
    return brentq(lambda t: outlet(t) - share, 1e-3 * t_mean, 5 * t_mean)


def arrival_run(n, length, v, disp, face, share=0.01):
    t = np.linspace(0, 1.05 * length / v, 2101)
    tt, y = run(n, length, v, t[-1], disp, face, t)
    return float(np.interp(share, y[-1], tt))


def euler_run(n, length, v, courant, t_end, scheme):
    """Fixed steps, upwind; used to show the diffusion added by the time step."""
    dz = length / n
    c, k = np.zeros(n), round(t_end * v / (courant * dz))
    for _ in range(k):
        if scheme == "explicit":
            c = c - courant * (c - np.concatenate(([1.0], c[:-1])))
        else:
            up = 1.0
            for i in range(n):
                up = c[i] = (c[i] + courant * up) / (1 + courant)
    return c


def width(c, dz):
    """Variance of the position of the front, from the differences of neighbours."""
    w = -np.diff(np.concatenate(([1.0], c, [0.0])))
    z = np.arange(len(w)) * dz
    m = (w * z).sum() / w.sum()
    return (w * (z - m) ** 2).sum() / w.sum()


def main() -> None:
    L, v = constant("front_bed_length"), constant("front_interstitial_velocity")
    dp, dm = constant("front_bead_diameter"), constant("front_molecular_diffusivity")
    D = 0.8 * dm + 0.5 * v * dp
    tm = L / v
    exact = arrival(lambda t: spread_front(L, t, v, D), 0.01, tm)
    lines = [f"L = {L} m, v = {v} m/s, L/v = {tm} s",
             f"D_ax = 0.8 x {dm:g} + 0.5 x {v} x {dp:g} = {D:.3g} m2/s",
             f"1 % at the outlet, formula: {exact:.2f} s; first guess {tm - 2.326 * math.sqrt(2 * D * tm) / v:.2f} s",
             f"s at 10 s = {100 * math.sqrt(2 * D * tm):.2f} cm",
             "upwind, D_ax = 0:   N   D_num    D_num/D_ax   1 % time   s(cm)   1 % time by the program"]
    lines[-1] = "upwind, D_ax=0: N  D_num   ratio  1% time  s(cm)  1% by run"
    for n in (10, 20, 50, 100, 500, 1000):
        dn = v * L / n / 2
        run1 = f"{arrival_run(n, L, v, 0, 'upwind'):8.2f}" if n <= 100 else "       -"
        lines.append(f"{n:15d} {dn:8.1e} {dn / D:6.2f} {arrival(lambda t: tanks(t, n, tm), .01, tm):8.2f}"
                     f" {100 * math.sqrt(2 * dn * tm):6.1f} {run1}")
    lines.append("with D_ax: N  upwind  formula(D_ax+D_num)  limited")
    for n in (50, 100, 200, 400):
        tot = D + v * L / n / 2
        lines.append(f"{n:12d} {arrival_run(n, L, v, D, 'upwind'):7.2f}"
                     f" {arrival(lambda t: spread_front(L, t, v, tot), .01, tm):7.2f}"
                     f" {arrival_run(n, L, v, D, 'limited'):7.2f}")
    a, b = arrival_run(200, L, v, D, "upwind"), arrival_run(400, L, v, D, "upwind")
    lines.append(f"200 and 400 cells upwind, extrapolated 2b-a: {2 * b - a:.2f} s")
    write_output(__file__, "g_arrival", lines)
    publish("ch07", {"inert_bed_one_percent_arrival": {
        "value": round(exact, 3), "unit": "s", "tag": "computed", "retrieved": "2026-12-24",
        "note": "1 % of the inlet concentration at the outlet of the 1 m non-adsorbing bed, 0.1 m/s",
        "source": "companion/ch07/front.py"}})

    # profiles at half time
    n, half = 50, tm / 2
    z = (np.arange(n) + .5) * L / n
    ys = {f: run(n, L, v, half, 0, f)[1][:, -1] for f in ("upwind", "central", "limited")}
    save("ch07-profiles.csv", ["z", "u", "c", "l"], zip(z, ys["upwind"], ys["central"], ys["limited"]))
    lines = [f"50 cells, 5 s: central min {ys['central'].min():.3f}, max {ys['central'].max():.3f};"
             f" upwind min {ys['upwind'].min():.1e}, max {ys['upwind'].max():.3f}"]
    c = np.array([1.0, 0, 0, 0])
    for f in ("upwind", "central"):
        lines.append(f"{f}: dc/dt x dz/v for cells 1,0,0,0 = " +
                     " ".join(f"{x:.2f}" for x in rate(c, 1, 1, 0, f)))
    dn = v * L / n / 2
    inner = 1 + np.arange(n - 2)
    split = -v * (c5 := ys["upwind"])[inner + 1] / (2 * L / n) + v * c5[inner - 1] / (2 * L / n) \
        + dn * (c5[inner + 1] - 2 * c5[inner] + c5[inner - 1]) / (L / n) ** 2
    lines.append(f"upwind = central + diffusion, largest difference: "
                 f"{abs(split - rate(c5, v, L / n)[inner]).max():.1e}")
    write_output(__file__, "f_faces", lines)

    lines = ["variance of the front after 5 s, 100 cells, divided by v dz t", "Co   explicit  1-Co   implicit  1+Co"]
    for co in (0.25, 0.5, 1.0):
        e, i = (width(euler_run(100, L, v, co, half, s), L / 100) / (v * L / 100 * half)
                for s in ("explicit", "implicit"))
        lines.append(f"{co:4.2f} {e:8.3f} {1 - co:6.2f} {i:9.3f} {1 + co:6.2f}")
    write_output(__file__, "g_timestep", lines)

    t = np.linspace(0.05, 20, 400)
    cols = [tanks(t, k, tm) for k in (10, 100, 500)] + [spread_front(L, t, v, D)]
    save("ch07-outlet.csv", ["t", "a", "b", "c", "d"], zip(t, *cols))


if __name__ == "__main__":
    main()
