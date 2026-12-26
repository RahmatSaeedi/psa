"""The base case on the fine grid, and what the grid does to it.

    python companion/psa/base_case.py          (about two minutes)

Slower than a minute because the last line uses 60 cells per bed.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
from bookdata import publish, write_output                     # noqa: E402
from psa.cycle import FINE, simulate                           # noqa: E402
from psa.parameters import MOL_PER_NM3, Cycle                  # noqa: E402


def run(cells):
    return simulate(Cycle(purity=0.93), cells=cells,
                    halves=60 if cells >= FINE else 200)


def base(r):
    c, m2 = r.cycle, r.cycle.bed.area
    mass = r.bed_size * r.product * 3600 / MOL_PER_NM3
    nm3 = r.product * 3600 / MOL_PER_NM3
    ends = r.trace[: len(r.trace) // 2]
    return [
        "Base case: two beds, LiLSX, dry air, feed 25 C, adiabatic",
        f"bed {c.bed.length} m high; half cycle: pressurise {c.t_pr:.0f} s,"
        f" adsorb {c.t_ad:.0f} s, equalise {c.t_eq:.0f} s",
        f"cycle {c.t_cycle:.0f} s; feed {c.P_feed / 1e5:.1f} bar, waste"
        f" {c.P_waste / 1e5:.3f} bar (absolute)", "",
        f"product            {100 * r.purity:.2f} % O2, {100 * r.Ar:.2f} %"
        f" Ar, {100 * (1 - r.purity - r.Ar):.2f} % N2",
        f"recovery of O2     {100 * r.recovery:.1f} %",
        f"productivity       {1000 * r.productivity:.3f} mmol O2/(kg s)",
        f"specific feed      {r.air_ratio:.2f} mol air / mol product",
        f"bed size factor    {r.bed_size:.1f} kg zeolite per Nm3/h of"
        " product",
        f"energy             {r.energy:.2f} kWh/Nm3 (assumed: 1 stage,"
        f" efficiency {c.efficiency})",
        f"product flow       {r.product:.3f} mol/s per m2 of one bed ="
        f" {nm3:.0f} Nm3/(h m2)",
        f"zeolite            {mass:.0f} kg per m2 in both beds",
        f"with D = {c.bed.diameter} m     {nm3 * m2:.1f} Nm3/h from"
        f" {mass * m2:.0f} kg",
        f"mean bed pressure  {r.P_low / 1e5:.2f} to {r.P_high / 1e5:.2f} bar;"
        f" after equalising {ends[-1, 1] / 1e5:.2f} bar",
        f"temperature        {r.T_min - 273.15:.0f} to"
        f" {r.T_max - 273.15:.0f} C somewhere in the bed",
        f"velocity (empty)   up to {r.u_up:.2f} m/s upwards,"
        f" {r.u_down:.2f} m/s downwards",
        f"purge/feed volume  {r.purge_ratio:.2f}",
        f"moles lost by the program   {np.abs(r.closure).max():.0e} of the"
        " feed",
        f"energy lost by the program  {abs(r.closure_energy):.0e} of the"
        " heat of the swing",
        f"steady: {r.steady}; hottest change {r.T_drift:.2f} K per cycle"]


def main():
    grids = (10, 15, 20, 30, 40, 60)
    with ProcessPoolExecutor(6) as pool:
        out = dict(zip(grids, pool.map(run, grids)))
    write_output(__file__, "base_case", base(out[FINE]))
    lines = ["cells  recovery %  product mol/(m2 s)  bed size  steady"]
    for n, r in out.items():
        lines.append(f"{n:4d}     {100 * r.recovery:6.2f}         "
                     f"{r.product:6.3f}          {r.bed_size:5.2f}    "
                     f"{r.steady}")
    a, b = out[20], out[60]
    lines.append(f"fast grid (20) against 60 cells: recovery"
                 f" {100 * (a.recovery / b.recovery - 1):+.1f} %, product"
                 f" {100 * (a.product / b.product - 1):+.1f} %")
    a = out[40]
    lines.append(f"fine grid (40) against 60 cells: recovery"
                 f" {100 * (a.recovery / b.recovery - 1):+.1f} %, product"
                 f" {100 * (a.product / b.product - 1):+.1f} %")
    write_output(__file__, "grid", lines)
    r = out[FINE]
    lines = ["  t s    P_A bar  P_B bar  tank bar  y_O2 at product end A"]
    for t in np.arange(0, r.cycle.t_cycle + 0.1, 3.0):
        i = min(np.searchsorted(r.trace[:, 0], t), len(r.trace) - 1)
        x = r.trace[i]
        lines.append(f"{x[0]:5.1f}   {x[1] / 1e5:6.3f}   {x[2] / 1e5:6.3f}"
                     f"   {x[3] / 1e5:6.3f}     {x[4]:.4f}")
    write_output(__file__, "base_pressures", lines)
    keep = [("recovery", r.recovery, "", "O2 in product / O2 in feed"),
            ("argon_in_product", r.Ar, "", "mole fraction of Ar"),
            ("productivity", r.productivity, "mol/(kg s)", "O2 per kg"),
            ("specific_feed", r.air_ratio, "", "mol air / mol product"),
            ("bed_size_factor", r.bed_size, "kg h/Nm3",
             "zeolite of both beds per Nm3/h of product"),
            ("specific_energy", r.energy, "kWh/Nm3",
             "compressor only, one stage, assumed efficiency"),
            ("product_flow", r.product, "mol/(m2 s)",
             "per m2 of one bed"),
            ("temperature_high", r.T_max, "K", "hottest cell"),
            ("temperature_low", r.T_min, "K", "coldest cell")]
    publish("psa", {name: dict(
        value=float(f"{v:.5g}"), unit=unit, tag="computed",
        note=f"base case of the simulator, 93 % O2: {note}",
        source="companion/psa/base_case.py", retrieved="2026-12-24")
        for name, v, unit, note in keep})


if __name__ == "__main__":
    main()
