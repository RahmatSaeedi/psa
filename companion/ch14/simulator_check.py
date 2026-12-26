"""Chapter 14, lesson g: the purge sweep repeated with the simulator companion/psa.

    python companion/ch14/simulator_check.py      (several minutes, one process per case)

The simulator has what the stage model leaves out: finite rate of mass transfer, heat,
pressure drop, valves. Classic four-step cycle (no equalisation), default bed and pellets.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import write_output  # noqa: E402

VALVES = (0.0, 3e-6, 4e-6, 5e-6, 6.5e-6, 8e-6, 1.0e-5)   # size of the purge valve
BEST = 5e-6
VARIANTS = (("as above", 0.0, None), ("wall removes the heat, 3000 W/(m2 K)", 3000.0, None),
            ("pellets of half the diameter", 0.0, 0.5), ("both", 3000.0, 0.5))


def one(case):
    from dataclasses import replace
    from psa import Cycle, simulate
    size, wall, part = case
    flow = {} if size else {"product_flow": 0.4}           # valve closed: 93 % is out of reach
    cy = Cycle(t_eq=0, C_purge=size, purity=0.93 if size else None, **flow)
    cy = replace(cy, bed=replace(cy.bed, wall_h=wall))
    if part:
        cy = replace(cy, sorbent=replace(cy.sorbent, d_p=part * cy.sorbent.d_p))
    r = simulate(cy, halves=600)
    mass = 2 * cy.bed.length * (1 - cy.bed.eps_b) * cy.sorbent.pellet_density
    net = r.product * cy.t_cycle / mass
    purge = r.purge_ratio * r.feed * cy.t_cycle / mass * r.P_low / r.P_high
    return (size, r.purge_ratio, r.purity, r.recovery, net, purge / (purge + net),
            r.P_high / 1e5, r.P_low / 1e5, r.T_min - 273.15, r.T_max - 273.15, r.halves, r.steady)


def main():
    cases = [(v, 0.0, None) for v in VALVES] + [(BEST, w, d) for _, w, d in VARIANTS[1:]]
    with ProcessPoolExecutor(5) as pool:
        rows = list(pool.map(one, cases))
    n = len(VALVES)
    tests = [rows[VALVES.index(BEST)], *rows[n:]]
    rows = rows[:n]
    lines = ["valve    volume purity recov.  net    purge  P_H   P_L   Tmin  Tmax  halves",
             "          ratio                mol/kg   g    bar   bar    C     C",
             *("%8.1e %6.3f %6.3f %6.3f %7.4f %6.3f %5.2f %5.2f %5.1f %5.1f %4d%s"
               % (*r[:11], "" if r[11] else "*") for r in rows),
             "halves: half cycles computed; *: not yet steady by the simulator's test",
             f"one input changed at a time, valve {BEST:g}: net mol/kg, recovery, g, Tmax",
             *(f"  {name:38s} {r[4]:.4f} {r[3]:.3f} {r[5]:.3f} {r[9]:.1f}" + ("" if r[11] else " *")
               for (name, _, _), r in zip(VARIANTS, tests))]
    print("\n".join(lines))
    write_output(__file__, "g_simulator", lines)


if __name__ == "__main__":
    main()
