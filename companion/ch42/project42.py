"""Chapter 42, project section: which numbers of the example plant change in the plant of the book.

    python companion/ch42/project42.py

Every value of the project is read by name from companion/design. The same relations as in the
lessons are used; only the inputs differ. The run with a feed valve that opens to 70 % is a run of
the EXAMPLE plant (expected/runs.json): it shows a direction, not a number of the project.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read, write_output                        # noqa: E402
from ch42 import diagnosis as d                                # noqa: E402
from ch42.faulty_plant import example                          # noqa: E402
from ch42.hold import CASE                                     # noqa: E402
from ch42.signatures import load                               # noqa: E402

P0, T0 = 101.325, 273.15                                       # kPa, K
NM = 3600 / d.MOL                                              # mol/s -> Nm3/h
RT = d.R * 298.15


def p(key):
    return read("design", key)


def spare(p_out, p_w, t_out):
    """m_c: compressor capacity over the air use of one train at full load, minus 1.
    p_out, p_w in kPa, t_out in C."""
    suction = p_out - 100 * p("compressor_intake_drop")
    air = (p("compressor_suction_flow") * (suction - p_w) / P0 * T0 / (T0 + t_out)
           * (1 - p("compressor_air_lost")))
    return air / p("feed_flow") - 1


def fall_time(volume, size, P1=6e5, P2=5e5, extra=0.0):
    """s from P1 to P2 (Pa) of a closed bed with a leak `size`, mol/(s Pa);
    `extra` is gas space (m3) outside the zeolite."""
    bed, mean = d.ClosedBed(), (P1 + P2) / 2
    gas = volume * bed.eps * (1 + bed.ratio(mean)) + extra
    return gas * (P1 - P2) / (RT * mean * size)


def tank_constant():
    """min: gas of the delivery tank at the start pressure, hot day, over the flow of one train."""
    normal = (p("oxygen_tank_volume") * 100 * p("oxygen_tank_start") / P0 * T0
              / (T0 + p("site_herat_temperature_hot")))
    return normal, 60 * normal / p("train_capacity")


def shortest_cycle(m):
    feed, product = p("feed_flow_molar"), p("train_capacity") / NM
    return p("cycle_time") * (feed - product) / (feed * (1 + m) - product)


def numbers():
    c, g = example(), load()["healthy"]
    A = c.bed.area
    size = CASE * c.C_waste * A                                # mol/(s Pa), today's leak
    leak = size * 6e5 * NM
    hot = spare(p("site_herat_pressure_standard"), p("site_herat_water_pressure_hot"),
                p("site_herat_temperature_hot"))
    cold = spare(p("site_herat_pressure_standard"), 0.0, p("site_herat_temperature_cold"))
    lam = leak / p("feed_flow") * p("cycle_adsorb_time") / p("cycle_time")
    lam_example = leak / (g["feed"] * A * NM) * c.t_ad / c.t_cycle
    V, Vp = A * c.bed.length, p("bed_zeolite_volume")
    normal, tau = tank_constant()
    today = load()["waste 3.5"]
    gap = (today["feed_1"] - today["feed_2"]) * A              # mol/s, as in lesson d
    dP1 = RT * gap * c.t_cycle / 2 / 1e5                       # bar, receiver of 1 m3
    return dict(gap=gap, dP1=dP1, dP=dP1 / p("air_receiver_volume"), leak=leak, size=size, hot=hot, cold=cold, lam=lam, lam_example=lam_example,
                V=V, Vp=Vp, extra=p("vessel_volume") - Vp, t=fall_time(V, size),
                tp=fall_time(Vp, size), tp_most=fall_time(Vp, size, extra=p("vessel_volume") - Vp),
                normal=normal, tau=tau, tmin=shortest_cycle(hot),
                stage=p("valve_feed_kv_start") / p("valve_feed_kv_full"))


def main():
    n, c, runs = numbers(), example(), load()
    A = c.bed.area
    lines = [
        "                                    example   project",
        f"bed diameter, height, m           {c.bed.diameter:g} x {c.bed.length:g}"
        f"   {p('vessel_inner_diameter'):g} x {p('bed_height'):g}",
        f"zeolite volume of a bed, m3        {n['V']:.4f}    {n['Vp']:.4f}",
        f"steps, s                          {c.t_pr:g}/{c.t_ad:g}/{c.t_eq:g}"
        f"    {p('cycle_pressurise_time'):g}/{p('cycle_adsorb_time'):g}/{p('cycle_equalise_time'):g}",
        f"cycle, s                              {c.t_cycle:g}        {p('cycle_time'):g}",
        f"cycle valves                           8        {p('valve_count_train'):g}",
        f"product, Nm3/h                      {c.product_flow * A * NM:.1f}      {p('train_capacity'):.1f}",
        f"air, Nm3/h                         {runs['healthy']['feed'] * A * NM:.1f}     {p('feed_flow'):.1f}",
        "", "compressor of one train at full load, Herat",
        f"  suction {p('site_herat_pressure_standard') - 100 * p('compressor_intake_drop'):.2f} kPa",
        f"  42 C:  m_c {n['hot']:.4f}, healthy load {100 / (1 + n['hot']):.1f} %",
        f"  -15 C: m_c {n['cold']:.4f}, healthy load {100 / (1 + n['cold']):.1f} %",
        f"leak of today {n['leak']:.1f} Nm3/h: lambda example {n['lam_example']:.4f},"
        f" project {n['lam']:.4f}",
        f"  load of the project at 42 C with this leak {100 * (1 + n['lam']) / (1 + n['hot']):.1f} %",
        f"shortest cycle of the project at 42 C {n['tmin']:.1f} s",
        f"receiver: difference of dP for {n['gap']:.3f} mol/s: 1 m3 {n['dP1']:.2f} bar,"
        f" project {n['dP']:.3f} bar",
        "", "closed bed, 6 to 5 bar, same leak, isothermal relation",
        f"  example {n['t']:.1f} s; project {n['tp']:.1f} s,"
        f" at most {n['tp_most']:.1f} s with {n['extra']:.4f} m3 more gas space",
        "", "delivery tank",
        f"  {n['normal']:.1f} Nm3 at 7 bar and 42 C; time constant {n['tau']:.1f} min",
        f"  share of a sudden change seen behind it after 20 min {1 - math.exp(-20 / n['tau']):.3f}",
        f"  supply at the design peak {p('oxygen_tank_time_cooling'):.1f} min,"
        f" restart {p('plant_restart_time'):g} min",
        "", f"first feed valve of a bed alone: {n['stage']:.3f} of the full Kv"]
    nm = A * NM
    for name in ("healthy", "feed 3", "feed valve 0.7"):
        r = runs[name]
        lines.append(f"  example, {name:14s} air {r['feed_1'] * nm:.1f} {r['feed_2'] * nm:.1f} Nm3/h,"
                     f" load {r['load']:.1f} %,")
        lines.append(f"      highest pressure {r['P_1']:.2f} {r['P_2']:.2f} bar,"
                     f" purity {r['purity']:.1f} %")
    write_output(__file__, "project", lines)


if __name__ == "__main__":
    main()
