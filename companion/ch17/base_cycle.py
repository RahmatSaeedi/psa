"""Chapter 17, lessons a, e and f: the steady base case on the fine grid.

    python companion/ch17/base_cycle.py           (two or three minutes)

One run of the simulator; its pressures, profiles and flows go to the
figures and to hand checks that do not use the program's own totals.
"""
import csv
import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import publish, write_output                     # noqa: E402
from psa.cycle import FINE, simulate                           # noqa: E402
from psa.parameters import (AIR, AR, CP, MOL_PER_NM3, N2, O2,  # noqa: E402
                            R, Cycle)

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")


def table(name, head, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.5g}" for v in r] for r in rows])


def thin(a, step):
    """Rows of a trace at least `step` seconds apart, and the last."""
    keep, last = [], -1e9
    for i, t in enumerate(a[:, 0]):
        if t - last >= step or i == len(a) - 1:
            keep.append(i)
            last = t
    return a[keep]


def purity_from_nitrogen(psi, y_N):
    """O2 in the product if a share psi of the O2 and of the Ar of the
    feed arrives (their constants are equal) and y_N is nitrogen."""
    return (1 - y_N) * AIR[O2] / (AIR[O2] + AIR[AR])


def main():
    r = simulate(Cycle(purity=0.93), cells=FINE, halves=60)
    cy, half = r.cycle, r.cycle.t_cycle / 2
    tr = thin(r.trace, 0.4)
    table("ch17-pressures", ("t", "PA", "PB", "tank", "y"),
          [(a[0], a[1] / 1e5, a[2] / 1e5, a[3] / 1e5, 100 * a[4])
           for a in tr])
    for key, name in (("adsorb A", "ads"), ("adsorb B", "purge"),
                      ("equalise A", "eqa"), ("equalise B", "eqb"),
                      ("pressurise A", "pre")):
        z, y, q, T, P = r.profiles[key]
        table("ch17-profile-" + name, ("z", "yN", "yO", "qN", "T"),
              zip(z, 100 * y[N2], 100 * y[O2], q[N2], T - 273.15))
    # --- tank: slope of its pressure while no bed delivers ------------
    V = cy.tank * cy.bed.length
    slope = r.product * R * cy.T_feed / V
    i, j = np.searchsorted(r.trace[:, 0], (1.0, 10.0))
    seen = (r.trace[i, 3] - r.trace[j, 3]) / (r.trace[j, 0]
                                              - r.trace[i, 0])
    # --- the waste, from the balance alone ----------------------------
    psi, ratio = r.recovery, r.air_ratio
    y_w = (ratio * AIR[O2] - r.purity) / (ratio - 1)
    y_n = 1 - r.purity - r.Ar
    s, b = cy.sorbent, cy.bed
    rho_b = (1 - b.eps_b) * s.pellet_density
    mass = rho_b * b.length                            # one bed, kg/m2
    n_p = r.product * half                             # per bed and cycle
    q_mean = r.profiles["adsorb A"][2].mean(1)
    C_bed = mass * (s.cp + CP @ q_mean)
    cycles = C_bed / (n_p * CP[O2])
    swing = (r.profiles["adsorb A"][2] - r.profiles["adsorb B"][2]
             ).mean(1)
    warm = (np.array(s.heat) @ swing) / s.cp
    seen_T = (r.profiles["adsorb A"][3] - r.profiles["adsorb B"][3]).mean()
    out = [
        f"product {r.product:.4f} mol/(s m2), feed {r.feed:.3f}, purity"
        f" {100 * r.purity:.2f} %, Ar {100 * r.Ar:.2f} %, N2"
        f" {100 * y_n:.2f} %",
        f"recovery {100 * psi:.2f} %, mol feed / mol product {ratio:.3f}",
        f"D = {b.diameter} m: area {b.area:.4f} m2, product"
        f" {r.product * b.area:.4f} mol/s ="
        f" {r.product * b.area * 3600 / MOL_PER_NM3:.2f} Nm3/h, zeolite"
        f" {2 * mass * b.area:.0f} kg",
        f"feed of the pair {r.feed * b.area * 3600 / MOL_PER_NM3:.0f}"
        " Nm3/h of dry air",
        f"tank {V:.2f} m3/m2: falling {slope:.0f} Pa/s by hand,"
        f" {seen:.0f} Pa/s in the program (1 to 10 s)",
        f"O2 in the waste from the balance {100 * y_w:.2f} %",
        f"purity from N2 and recovery, Ar like O2:"
        f" {100 * purity_from_nitrogen(psi, y_n):.2f} %",
        f"thermal: bed {mass:.1f} kg/m2, C {C_bed / 1e3:.0f} kJ/(K m2),"
        f" product {n_p:.1f} mol/m2 per bed and cycle,"
        f" {cycles:.0f} cycles",
        f"swing of loading {swing[0]:.3f} N2, {swing[1]:.4f} O2 mol/kg;"
        f" warming by hand {warm:.1f} K, program {seen_T:.1f} K",
        f"purge/feed volume {r.purge_ratio:.3f}; largest closure"
        f" {np.abs(r.closure).max():.1e}, energy"
        f" {abs(r.closure_energy):.1e}",
        "stored in the last half cycle / fed "
        + " ".join(f"{v:.1e}" for v in r.stored),
        f"steady {r.steady}, drift {r.T_drift:.3f} K per cycle,"
        f" T {r.T_min - 273.15:.1f} to {r.T_max - 273.15:.1f} C"]
    write_output(__file__, "e_base", [w for s in out for w in textwrap.wrap(
        s, 76, subsequent_indent="  ")])
    np.savez(os.path.join(HERE, "base_cycle.npz"), trace=r.trace,
             profile=np.array([r.profiles["adsorb A"][3],
                               r.profiles["adsorb B"][3]]))
    now = dict(tag="computed", source="companion/ch17/base_cycle.py",
               retrieved="2026-12-25")
    publish("ch17", {
        "product_flow_small_pair": dict(
            value=float(f"{r.product * b.area * 3600 / MOL_PER_NM3:.4g}"),
            unit="Nm3/h", note="base case of the simulator, two beds of"
            " 0.5 m, 93 % O2; NOT validated for this size", **now)})


if __name__ == "__main__":
    main()
