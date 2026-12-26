"""Chapter 42, lesson e: one bed, all valves closed, one valve leaks. The full
balances of companion/psa (moles, energy, uptake rate) follow the pressure; the
hand formula of the lesson is the second route.

    python companion/ch42/hold.py
"""
from __future__ import annotations

import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output                              # noqa: E402
from ch42 import diagnosis as d                                # noqa: E402
from psa.column import Column, Port                            # noqa: E402
from psa.parameters import AIR, LILSX, P_ATM, Bed              # noqa: E402

CSV = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
OPEN = 1.2e-4                  # open waste valve, mol/(s Pa m2), companion/psa
LENGTH = 1.2                   # m
CASE = 0.035                   # the leak of the chapter, share of the open valve


def follow(share, seconds=180.0, P=6e5, cells=20, every=5.0, inward=False,
           sorbent=LILSX):
    """[(t, mean P in bar)] of a closed bed full of air."""
    col = Column(sorbent, Bed(), cells, 1)
    col.fill(P, AIR, 298.15)
    port = Port(0, P=6e5 if inward else P_ATM, y=AIR, C=share * OPEN,
                way=1 if inward else -1)
    t, dt, out, nxt = 0.0, 1e-3, [(0.0, P / 1e5)], every
    while t < seconds - 1e-9:
        done, dt = col.step(min(dt, 0.25, nxt - t), [port])
        t += done
        if t >= nxt - 1e-9:
            out.append((t, col.P.mean() / 1e5))
            nxt += every
    return out, col


def main():
    bed = d.ClosedBed()
    lines = [f"B = {bed.B * 1e5:.4f} 1/bar, eps_t = {bed.eps:.4f}, rho_b ="
             f" {bed.rho:.1f} kg/m3, Q = {bed.Q / 1000:.2f} kJ/mol",
             "P bar   storage ratio   adiabatic   dP/dT closed bar/K   empty"]
    for P in (1.5, 2, 3, 4, 5, 6):
        lines.append(f"{P:4.1f} {bed.ratio(P * 1e5):12.3f}"
                     f" {d.adiabatic_ratio(bed, P * 1e5):12.3f}"
                     f" {bed.per_kelvin(P * 1e5) / 1e5:14.4f} {P / 298.15:14.4f}")
    lines += ["", "seconds from 6 to 5 bar: empty vessel, isothermal, adiabatic,"
              " simulator"]
    for x in (0.0025, 0.01, CASE):
        s = x * OPEN / LENGTH
        run, col = follow(x, 1.6 * bed.leak_time(6e5, 5e5, s), every=0.5)
        t, P = np.array(run).T
        at = np.interp(-5.0, -P, t)
        lines.append(f"leak {100 * x:4.2f} %: {bed.empty_time(6e5, 5e5, s):7.1f}"
                     f" {bed.leak_time(6e5, 5e5, s):7.1f}"
                     f" {d.adiabatic_leak_time(bed, 6e5, 5e5, s):7.1f} {at:7.1f}")
        if x == CASE:
            lines.append(f"   bed colder by {298.15 - col.T.mean():.2f} K at the"
                         f" end ({t[-1]:.0f} s, {P[-1]:.2f} bar)")
    # one gas in place of two: the composition cannot change
    import dataclasses
    B = bed.B
    alike = dataclasses.replace(
        LILSX, heat=(bed.Q,) * 3, b0=(B * np.exp(-bed.Q / (d.R * bed.T)),) * 3)
    t, P = np.array(follow(CASE, 45, every=0.5, sorbent=alike)[0]).T
    lines.append(f"{100 * CASE:g} %, all gases with the same b and Q: simulator"
                 f" {np.interp(-5.0, -P, t):.1f} s")
    # the test read by hand: time from 6 to 5 bar, rounded to 0.1 s
    V = LENGTH * np.pi / 4 * 0.5**2
    slope, mid = 1e5 / round(at, 1), 5.5e5
    base = V * bed.eps / (d.R * bed.T * mid) * slope
    per = 3600 / 44.615                                  # mol/s -> Nm3/h
    lines += ["", f"{at:.1f} s; volume {V:.4f} m3; slope {slope:.0f} Pa/s at 5.5 bar;"
              f" ratio {bed.ratio(mid):.3f}, adiab."
              f" {d.adiabatic_ratio(bed, mid):.3f}"]
    for name, k in (("empty vessel", 0), ("isothermal", bed.ratio(mid)),
                    ("adiabatic", d.adiabatic_ratio(bed, mid))):
        c = base * (1 + k)
        lines.append(f"{name:13s} C = {c:.3e} mol/(s Pa), at 6 bar"
                     f" {c * 6e5:.4f} mol/s = {c * 6e5 * per:.1f} Nm3/h")
    true = CASE * OPEN * V / LENGTH
    lines.append(f"put in        C = {true:.3e} mol/(s Pa), at 6 bar"
                 f" {true * 6e5:.4f} mol/s = {true * 6e5 * per:.1f} Nm3/h")
    dP = bed.per_kelvin(5e5)
    small = V * bed.eps * (1 + bed.ratio(5e5)) / (d.R * bed.T * 5e5) * dP / 3600
    lines.append(f"1 K at 5 bar = {dP / 1e5:.3f} bar; in one hour that looks like"
                 f" {small * 5e5 * per:.3f} Nm3/h")
    lines = [w for s in lines for w in (textwrap.wrap(
        s, 78, subsequent_indent="    ") if len(s) > 78 else [s])]
    write_output(__file__, "hold", lines)

    # figure: from 4 bar, three leaks tell three directions
    T = np.arange(0, 61, 2.0)
    out_ = np.array(follow(CASE, 60, 4e5, every=2.0)[0])[:, 1]
    in_ = np.array(follow(CASE * 5 / 12, 60, 4e5, every=2.0,
                         inward=True)[0])[:, 1]
    s = CASE * OPEN / LENGTH * d.R * bed.T            # no zeolite in the vessel
    empty = 4 * np.exp(-s * T)
    with open(os.path.join(CSV, "ch42-hold.csv"), "w", newline="\n") as fh:
        fh.write("t,out,in,tight,empty\n")
        for row in zip(T, out_, in_, 0 * T + 4, empty):
            fh.write(",".join(f"{v:.4f}" for v in row) + "\n")
    print(f"4 bar, 60 s: out {out_[-1]:.2f}, in {in_[-1]:.2f}, empty {empty[-1]:.2f}")


if __name__ == "__main__":
    main()
