"""Chapter 42: hand numbers that the lessons print, and the data of the figures.

    python companion/ch42/plots.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output                              # noqa: E402
from ch42 import diagnosis as d                                # noqa: E402
from ch42.faulty_plant import SPARE, example                   # noqa: E402
from ch42.match_faults import table                         # noqa: E402
from ch42.signatures import load                               # noqa: E402

CSV = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")


def write(name, head, rows):
    with open(os.path.join(CSV, name + ".csv"), "w", newline="\n") as fh:
        fh.write(head + "\n")
        for r in rows:
            fh.write(",".join(f"{v:.5g}" for v in r) + "\n")


def isotherm():
    b, q = d.nitrogen_b(298.15) * 1e5, d.constant("lilsx_saturation")
    f = lambda p: q * b * p / (1 + b * p)                      # noqa: E731
    slope = lambda p: q * b / (1 + b * p)**2                   # noqa: E731
    write("ch42-drop", "p,q", [(p, f(p)) for p in np.linspace(0, 5.5, 111)])
    pH, pL = 0.7808 * 6, 0.8 * 1.01325
    write("ch42-drop-low", "p,low",
          [(p, f(pL) + slope(pL) * (p - pL)) for p in (pL - .6, pL + .85)])
    write("ch42-drop-high", "p,high",
          [(p, f(pH) + slope(pH) * (p - pH)) for p in (pH - 1.6, pH + .8)])
    return b, pH, pL, f(pH), f(pL)


def share(name):
    return float(name.split()[-1])


def runs_to_csv(runs):
    good = runs["healthy"]
    # b: purity against product flow
    load = [("healthy", 0)] + [(f"flow+{k}", k) for k in (4, 6, 8, 16)]
    write("ch42-load", "x,y", [(k, runs[n]["purity"]) for n, k in load])
    write("ch42-floor", "x,y",
          [(k, d.purity_floor(good["purity"], k / 100)) for k in range(0, 17)])
    # c: leak of the waste valve of bed 1
    leak = [("healthy", 0.0)] + sorted(((n, share(n)) for n in runs
                                        if n.startswith("waste ") and "both" not in n),
                                       key=lambda v: v[1])
    write("ch42-leak", "x,y,load,P", [(x, runs[n]["purity"], min(100, runs[n]["load"]),
                                       runs[n]["receiver"]) for n, x in leak])
    # f: temperature swing against height
    names = ("healthy", "waste 3.5", "dead 5", "dead 10")
    rows = []
    for k in range(20):
        rows.append([1.2 * (k + 0.5) / 20] + [
            (runs[n]["T_hot_1"][k] - runs[n]["T_cold_1"][k]
             + runs[n]["T_hot_2"][k] - runs[n]["T_cold_2"][k]) / 2 for n in names])
    write("ch42-swing", "z,good,leak,dead5,dead10", rows)
    # i: time of the adsorption step
    for tag, end in (("good", ""), ("leak", ", waste 3.5")):
        out = []
        for t in (20, 25, 29, 33, 41):
            key = f"t {t}{end}" if t != 33 else ("healthy" if not end else "waste 3.5")
            if key in runs:
                r = runs[key]
                out.append((t, r["purity"], min(100, r["load"]), r["receiver"]))
        write("ch42-time-" + tag, "t,y,load,P", out)


    # d: air of the two halves, h: today beside two signatures
    A = example().bed.area * 3600 / d.MOL
    write("ch42-symmetry", "k,one,two", [
        (k, runs[n]["feed_1"] * A, runs[n]["feed_2"] * A) for k, n in
        enumerate(("healthy", "dead 5", "compressor 0.9", "waste 3.5"), 1)])
    today, rows = table(runs)
    write("ch42-signature", "k,today,leak,dead", [
        (k + 1, today[k], rows["waste valve, bed 1"][0][k], rows["dead zeolite"][0][k])
        for k in range(6)])


def hand(runs):
    """Hand formulas of the lessons beside the runs."""
    g, c = runs["healthy"], example()
    A = c.bed.area
    use, made, cap = g["feed"] * A, c.product_flow * A, SPARE * g["feed"] * A
    cw = c.C_waste * A
    nm = 3600 / d.MOL
    lines = [f"area {A:.4f} m2; air {use:.3f} mol/s = {use * nm:.0f} Nm3/h; product"
             f" {made:.4f} mol/s = {made * nm:.1f} Nm3/h",
             f"compressor {cap:.3f} mol/s; open waste valve {cw:.3e} mol/(s Pa)",
             "", "b: extra flow, healthy run, floor"]
    for k in (4, 6, 8, 16):
        lines.append(f"  +{k:2d} % {runs[f'flow+{k}']['purity']:7.2f}"
                     f" {d.purity_floor(g['purity'], k / 100):7.2f}")
    s = (runs["flow+4"]["purity"] - g["purity"]) / 0.04
    lines += [f"  slope {s:.1f} points per unit of relative flow", "",
              "c: leak %, lambda, load hand/run %, receiver hand/run bar, purity"]
    for x in (0.5, 1, 2, 3, 3.5, 4, 5, 6):
        lam = d.leak_share_of_air(x / 100, cw, c.P_feed, use, c.t_ad, c.t_cycle)
        r = runs[f"waste {x:g}"]
        lines.append(f"  {x:3.1f} {lam:7.4f} {min(1, (1 + lam) / SPARE) * 100:7.1f}"
                     f" {min(100, r['load']):6.1f}"
                     f" {6 * d.receiver_ratio(SPARE - 1, lam):7.2f} {r['receiver']:5.2f}"
                     f" {r['purity']:7.2f}")
    one = d.leak_share_of_air(1, cw, c.P_feed, use, c.t_ad, c.t_cycle)
    lines += [f"  spare capacity used up at {100 * (SPARE - 1) / one:.2f} % leak", "",
              "d: air of bed 1 and 2, Nm3/h; purity of bed 1 and 2; half difference"]
    for n in ("healthy", "waste 1", "waste 1 both", "waste 3.5", "feed 3", "link 2",
              "dead 5", "compressor 0.9", "feed valve 0.7"):
        r = runs[n]
        f1, f2 = r["feed_1"] * A * nm, r["feed_2"] * A * nm
        lines.append(f"  {n:15s} {f1:6.1f} {f2:6.1f}  {r['purity_1']:6.2f}"
                     f" {r['purity_2']:6.2f}  {(f1 - f2) / 2:6.2f}")
    r1, rb = runs["waste 1"], runs["waste 1 both"]
    a, b = r1["feed_1"] - g["feed"], r1["feed_2"] - g["feed"]
    lines += [f"  linear rule: both valves 1 %: {(g['feed'] + a + b) * A * nm:.1f},"
              f" run {rb['feed'] * A * nm:.1f} Nm3/h"]
    r = runs["waste 3.5"]
    dn = (r["feed_1"] - r["feed_2"]) * A
    lines += [f"  1 m3 receiver: difference of dP {d.R * 298.15 * dn * 43 / 1e5:.2f} bar"
              f" for {dn:.3f} mol/s", "",
              "g: same 0.1 bar at the two ends",
              f"  slope ratio {d.slope_ratio(d.nitrogen_b(298.15), .7808 * 6e5, .8 * 101325):.2f}"]
    lo, hi = (g["purity"] - runs[k]["purity"] for k in ("P_L + 0.1", "P_H - 0.1"))
    lines += [f"  purity lost: waste side {lo:.2f}, feed side {hi:.2f}, ratio {lo / hi:.1f}",
              f"  lowest pressure, silencer 0.6: {runs['silencer 0.6']['P_low_1']:.3f}"
              f" bar, purity {runs['silencer 0.6']['purity']:.1f}; healthy {g['P_low_1']:.3f}",
              f"  bed drop x 3: purity {runs['ergun 3']['purity']:.2f}", "",
              "i: step s, cycle s, air needed at 6 bar, receiver hand/run, purity, load"]
    W = (g["feed"] - c.product_flow) * A * c.t_cycle
    for t in (20, 25, 29, 33, 41):
        cyc = 2 * (t + 10)
        need = made + W / cyc
        r = runs[f"t {t}"] if t != 33 else g
        lines.append(f"  {t} {cyc} {need:7.3f} {6 * min(1, cap / need):6.2f}"
                     f" {r['receiver']:6.2f} {r['purity']:7.2f} {min(100, r['load']):6.1f}")
    tc = W / (cap - made)
    lines += [f"  waste per cycle {W:.1f} mol; shortest cycle {tc:.1f} s, step"
              f" {tc / 2 - 10:.1f} s"]
    for n in ("waste 3.5", "t 25, waste 3.5", "t 20, waste 3.5", "waste 5",
              "t 25, waste 5", "t 25, waste 7", "dead 5", "t 25, dead 5", "dead 10",
              "t 25, dead 10"):
        r = runs[n]
        lines.append(f"  {n:16s} {r['purity']:6.2f} {r['receiver']:5.2f}"
                     f" {min(100, r['load']):6.1f}{'' if r['steady'] else ' *'}")
    V = c.tank * c.bed.length * A
    leak = one * 0.035 * use
    lines += [f"  today (3.5 % leak): lambda {one * 0.035:.4f}, shortest cycle"
              f" {W / (cap - leak - made):.1f} s"]
    r = runs["t 20, waste 3.5, no limit"]
    lines.append(f"  20 s, 3.5 % leak, compressor without limit: {r['purity']:.2f} %"
                 f" at {r['receiver']:.2f} bar")
    lines += ["  * still moving by a few 0.1 point", "",
              f"j: tank {V:.3f} m3, 5.8 to 4.5 bar:"
              f" {V * 1.3e5 / (d.R * 298.15) / made:.0f} s"]
    lines += ["", "added after the reviews",
              "  air of each bed minus the healthy value, over the air of the plant"]
    for x in (2, 3, 3.5, 5):
        r = runs[f"waste {x:g}"]
        e = [(r[k] - g["feed"]) / (2 * g["feed"]) for k in ("feed_1", "feed_2")]
        lines.append(f"  {x:3.1f} %: formula {one * x / 100:.3f}, bed 1 {e[0]:+.3f},"
                     f" bed 2 {e[1]:+.3f}, sum {sum(e):+.3f}")
    r = runs["P_L + 0.165"]
    lines.append(f"  outside pressure + 0.165 bar: lowest {r['P_low_1']:.3f} bar,"
                 f" purity {r['purity']:.2f}")
    r = runs["today, flow+1"]
    lines.append(f"  3.5 % leak and 1 % more product: purity {r['purity']:.2f}")
    air, poor = d.ClosedBed(), d.ClosedBed(y=(0.4, 0.6))
    lines.append(f"  5.5 bar: ratio {air.ratio(5.5e5):.2f} for air,"
                 f" {poor.ratio(5.5e5):.2f} for 40 % N2")
    c_gas = 6e5 / (d.R * 298.15)
    u = use / (2 * A) / c_gas
    v, w = d.ergun(u, 0.39, 1.6e-3, 1.8e-5, c_gas * 0.02896)
    lines += [f"  Ergun at the mean air flow: u {u:.4f} m/s, {v:.0f} + {w:.0f} Pa/m,"
              f" {(v + w) * 1.2 / 100:.1f} mbar over 1.2 m",
              f"  thermometer of 30 s: {d.slow_thermometer(30, 86):.3f} of the swing"]
    # worked examples and exercises
    bed = d.ClosedBed()
    lines += ["", "examples: bed 0.8 m3, 4.00 to 3.90 bar in 60 s"]
    k = bed.ratio(3.95e5)
    C = 0.8 * bed.eps * (1 + k) / (d.R * bed.T * 3.95e5) * 1e4 / 60
    lines += [f"  ratio {k:.3f}; C {C:.3e}; at 6 bar {C * 6e5:.4f} mol/s ="
              f" {C * 6e5 * nm:.1f} Nm3/h",
              f"  3 bar: ratio {bed.ratio(3e5):.3f}, per K {bed.per_kelvin(3e5) / 1e5:.4f} bar"]
    return lines


def main():
    b, pH, pL, qH, qL = isotherm()
    print(f"b {b:.4f} 1/bar, p_H {pH:.3f}, p_L {pL:.3f}, q {qH:.3f} and {qL:.3f}")
    runs = load()
    runs_to_csv(runs)
    write_output(__file__, "hand", hand(runs))


if __name__ == "__main__":
    main()
