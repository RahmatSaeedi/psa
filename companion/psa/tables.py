"""Small parameter studies around the base case, all at 93 % O2.

    python companion/psa/tables.py cycle_time     one table, about 4 min
    python companion/psa/tables.py all            all, about 30 min

One line of a table is one run on the fast grid (20 cells): the program
changes one input and then looks for the product flow at which the
product again has 93 % O2. grid.txt gives the error of this grid. The
program is slow because every line is followed to a tight steady state
(see the run times in README.md). A line that ends with * was not yet
steady when the program stopped.
"""
from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
from bookdata import write_output                              # noqa: E402
from psa.cycle import simulate                                 # noqa: E402
from psa.parameters import (P_ATM, Bed, Cycle, Sorbent,        # noqa: E402
                            pressure_at_altitude)

BASE = Cycle()
ROW = "{:19s}{:>5}{:>7}{:>7}{:>6}{:>6}{:>6}{:>6}{:>5}{:>4}{:>5}"
HEAD = ROW.format("", "O2", "recov.", "prod.", "bed", "kWh/", "air/",
                  "P_low", "T", "T", "up")
UNIT = ROW.format("", "%", "%", "(a)", "size", "Nm3", "prod", "bar",
                  "min", "max", "m/s")


def cases(name):
    """List of (label, changes) for one table."""
    if name == "cycle_time":
        return [(f"t_ad = {t} s", dict(t_ad=float(t)))
                for t in (12, 18, 25, 33, 45, 60)]
    if name == "purge":
        return [(f"purge valve x {x}", dict(C_purge=x * BASE.C_purge))
                for x in (0.25, 0.5, 1, 1.5, 2.5, 4)]
    if name == "pressure":
        return [(f"P_H = {p:.1f} bar", dict(P_feed=p * 1e5))
                for p in (3.5, 4, 5, 6, 7, 8)]
    if name == "feed_temperature":
        return [(f"feed {t} C", dict(T_feed=273.15 + t))
                for t in (5, 15, 25, 35, 45)]
    if name == "altitude":
        out = []
        gauge = BASE.P_feed - P_ATM
        for h, place in ((0, "sea"), (920, "Herat"), (1790, "Kabul"),
                         (3000, "3000 m")):
            P = pressure_at_altitude(h)
            out.append((f"{place}, same gauge",
                        dict(P_ambient=P, P_waste=P, P_feed=P + gauge)))
        for h, place in ((1790, "Kabul"),):
            P = pressure_at_altitude(h)
            out.append((f"{place}, same abs.", dict(P_ambient=P,
                                                    P_waste=P)))
        return out
    if name == "leak":
        return [("tight valves", {})] + [
            (f"{v} valve {100 * x:g} %", {f"leak_{v}": x})
            for v, x in (("waste", 0.0025), ("waste", 0.005),
                         ("waste", 0.01), ("feed", 0.01), ("feed", 0.03),
                         ("link", 1.0))]
    if name == "variants":
        return [("base", {}),
                ("no equalisation", dict(t_eq=0.0)),
                ("same, purge x 2", dict(t_eq=0.0,
                                         C_purge=2 * BASE.C_purge)),
                ("product backfill", dict(C_backfill=1e-5)),
                ("pellets 1.0 mm", dict(sorbent=Sorbent(d_p=1.0e-3))),
                ("pellets 2.2 mm", dict(sorbent=Sorbent(d_p=2.2e-3))),
                ("wall 10 W/(m2 K)", dict(bed=Bed(wall_h=10.0))),
                ("VPSA 1.5 / 0.4 bar", dict(
                    P_feed=1.5e5, P_waste=0.4e5, C_feed=2.5e-4,
                    C_waste=5e-4, C_purge=8e-6, C_eq=1.5e-4,
                    C_product=2e-4, P_extra=0.1e5))]
    raise SystemExit(f"no table called {name}")


TABLES = ("cycle_time", "purge", "pressure", "feed_temperature",
          "altitude", "leak", "variants")


def one(job):
    label, change = job
    r = simulate(Cycle(purity=0.93, **change), halves=240)
    mark = "" if r.steady else " *"
    return ROW.format(
        label, f"{100 * r.purity:.1f}", f"{100 * r.recovery:.1f}",
        f"{r.product:.2f}", f"{r.bed_size:.1f}", f"{r.energy:.2f}",
        f"{r.air_ratio:.1f}", f"{r.P_low / 1e5:.2f}",
        f"{r.T_min - 273.15:.0f}", f"{r.T_max - 273.15:.0f}",
        f"{r.u_up:.2f}") + mark


def product_flow():
    """Purity and recovery against the product flow, which is now set."""
    flows = (1.2, 1.5, 1.8, 2.0, 2.2, 2.4, 2.8, 3.2)
    with ProcessPoolExecutor(8) as pool:
        out = list(pool.map(simulate, [Cycle(product_flow=f)
                                       for f in flows]))
    lines = ["product mol/(m2 s)   O2 %    Ar %   recovery %"]
    for r in out:
        lines.append(f"      {r.product:5.2f}         {100 * r.purity:5.1f}"
                     f"   {100 * r.Ar:5.2f}     {100 * r.recovery:5.1f}"
                     f"{'' if r.steady else ' *'}")
    write_output(__file__, "table_product_flow", lines)


def main(names):
    for name in names:
        if name == "product_flow":
            product_flow()
            continue
        with ProcessPoolExecutor(8) as pool:
            rows = list(pool.map(one, cases(name)))
        write_output(__file__, "table_" + name,
                     [HEAD, UNIT] + rows + [
                      "(a) mol/s per m2 of one bed; bed size: kg per Nm3/h"])


if __name__ == "__main__":
    wanted = sys.argv[1:] or ["cycle_time"]
    main(TABLES + ("product_flow",) if wanted == ["all"] else wanted)
