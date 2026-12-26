"""Chapter 25, lesson d: when does gas really pass the product valve, and how fast?

    python companion/ch25/product25.py      (about two minutes; writes diagrams/data/ch25-productflow.csv)

The product valve passes gas only while the bed is above the product tank. The simulator (project cycle,
waste path Kv 40) gives the seconds and the ratio peak / mean of that flow; the amount is that of the
project, not the higher product of the simulator. Mole balance of the tank: valve = V dP/dt/(R T) + outflow.
"""
import csv
import math
import os
import sys
import textwrap
from dataclasses import replace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, read, write_output  # noqa: E402
import numpy as np  # noqa: E402
from ch22 import variants22 as plan  # noqa: E402
from ch25 import valves as v  # noqa: E402
from psa import cycle as psa_cycle  # noqa: E402
from psa.parameters import MOL_PER_NM3  # noqa: E402

LIMIT = read("design", "line_product_velocity_limit")   # m/s, impingement, AIGA 021/20, 3 to 15 bar absolute


DATA = os.path.join(ROOT, "diagrams", "data", "ch25-productflow.csv")


def simulate(tank=plan.BASE.tank):
    """tank: volume of the product tank / volume of one bed. Rows t (s), length of the step (s), flow of the product valve (mol/s), bed pressure (bar); mean flow."""
    plan.TwoStage.small = plan.FEED_START / plan.BASE.C_feed
    psa_cycle.Plant = plan.TwoStage
    r = psa_cycle.simulate(replace(plan.BASE, C_waste=v.size_of_kv(40.0), tank=tank), halves=500)
    a, mean = np.array(r.trace)[:, :4], r.product * v.BED.area
    a = a[a[:, 0] <= r.cycle.t_cycle / 2]
    n = a[:, 3] * r.cycle.tank * v.VOL / (v.R * v.T)
    rows = np.column_stack(((a[1:, 0] + a[:-1, 0]) / 2, np.diff(a[:, 0]), np.diff(n) / np.diff(a[:, 0]) + mean,
                            a[1:, 1] / 1e5))
    return rows, mean


def store(rows, mean):
    with open(DATA, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["t", "dt", "n", "P", "mean"])
        w.writerows([[f"{x:.6g}" for x in (*row, mean)] for row in rows])


def valve_history():
    """The rows that simulate() stored: t, dt, n, P and the mean flow."""
    a = np.loadtxt(DATA, delimiter=",", skiprows=1)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[0, 4]


def velocity(n, D, P):
    return n * v.R * v.T / (P * 1e5) / v.gas.area(D)


def numbers(history=None):
    t, _, n, P, mean = history or valve_history()
    on = n > 0.02 * mean
    start, stop, peak = t[on][0], t[on][-1], int(np.argmax(n))
    half = read("design", "cycle_half_time")
    open_mean = read("design", "train_capacity") * MOL_PER_NM3 / 3600 * half / (stop - start)
    ratio = n[peak] / (mean * half / (stop - start))
    return dict(start=start, stop=stop, peak_at=t[peak], P=P[peak], ratio=ratio, mean=open_mean,
                peak=ratio * open_mean, simulated=n[peak])


def main():
    store(*simulate())
    k = numbers()
    ratio = read("design", "oxygen_buffer_volume") / v.VOL
    rows, mean = simulate(ratio)
    big = numbers((*rows.T, mean))
    bore = read("design", "line_product_bore")
    out = [f"product valve passes gas from {k['start']:.1f} to {k['stop']:.1f} s of the half cycle"
           f" = {k['stop'] - k['start']:.1f} s; peak at {k['peak_at']:.1f} s, bed {k['P']:.2f} bar",
           f"mean while it flows {k['mean']:.3f} mol/s; peak / mean {k['ratio']:.2f}; peak {k['peak']:.2f} mol/s",
           f"peak of the simulator itself, with its larger product: {k['simulated']:.2f} mol/s"]
    for D in (0.0157, read("design", "line_product_bore")):   # one size smaller; the project
        r = v.gas.line(k["peak"], k["P"] * 1e5, D, 4.0, 120, 1.5, v.gas.constant("steel_pipe_roughness"), v.T)
        out.append(f"bore {1000 * D:.1f} mm: mean {velocity(k['mean'], D, k['P']):.1f}, peak"
                   f" {velocity(k['peak'], D, k['P']):.1f} m/s, dP {r['dp'] / 1e5:.2f} bar, zeta {r['total']:.2f};"
                   f" with the product of the simulator {velocity(k['simulated'], D, k['P']):.1f} m/s")
    D = math.sqrt(4 * k["peak"] * v.R * v.T / (math.pi * k["P"] * 1e5 * LIMIT))
    out.append(f"least bore for {LIMIT:.0f} m/s at the peak: {1000 * D:.1f} mm")
    out.append(f"product tank of the project, {ratio:.2f} beds instead of {plan.BASE.tank:.0f}: peak"
               f" {big['peak']:.2f} mol/s at {big['P']:.2f} bar, {velocity(big['peak'], bore, big['P']):.1f} m/s")
    out = [w for x in out for w in textwrap.wrap(x, 78, subsequent_indent="    ")]
    write_output(__file__, "product_line", out)
    print("\n".join(out))


if __name__ == "__main__":
    main()
