"""Chapter 17, lessons f, g and h: grid error, comparison and calibration.

    python companion/ch17/ch17_validation.py   (seconds)

Reads sun_cases.npz (made by sun_cases.py), sun_feed.npz (made by
sun_feed.py), base_sweeps.json (made by base_sweeps.py) and the grid table
of the simulator.
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import write_output                              # noqa: E402
from sun_feed import MORE, SAME_AIR                            # noqa: E402
from sun_cases import (FEED, FIT, GRID, QP, TEST, Y,           # noqa: E402
                       Y_FEED, fit, predict)

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")
GRID_FILE = os.path.join(HERE, "..", "psa", "expected", "grid.txt")


def table(name, head, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])


def richardson(a, b, c):
    """(2^p, limit) from three values, the cells doubled each time."""
    ratio = (b - a) / (c - b)
    return ratio, c + (c - b) / (ratio - 1)


def bias(f, y):
    d = np.asarray(f) - np.asarray(y)
    return d.mean(), np.sqrt((d**2).mean())


def flow_at(purity, f, q=QP):
    """Product flow q at which the falling part of f gives this purity."""
    top = int(np.argmax(f))
    return float(np.interp(-purity, -f[top:], q[top:]))


def compare_feeds(f, new):
    """Lines: seven purities with both feeds; the ratio of the measured to
    the computed product at equal purity and equal air."""
    g = new["none|1.0"]
    out = ["", "product  measured  feed implied  difference  feed 16"
           "  difference"]
    for q, y, a, b in zip(QP, Y, f, g):
        out.append(f"{q:.1f}      {y:.1f}      {a:6.2f}        {a - y:+.2f}"
                   f"       {b:6.2f}   {b - y:+.2f}")
    mean, rms = bias(g, Y)
    out += [f"feed 16: mean {mean:+.2f}, rms {rms:.2f}", "",
            "measured / computed product at equal purity and equal air",
            "purity  measured  feed 16: computed ratio"
            "   feed implied: feed computed ratio"]
    for k in SAME_AIR:
        a = flow_at(Y[k], g)
        b = flow_at(Y[k], new[f"air|{k}"], QP[k] * np.array(MORE))
        out.append(f"{Y[k]:.1f}    {QP[k]:.1f}                {a:.2f}   "
                   f"{QP[k] / a:.2f}                {FEED[k]:.1f}  {b:.2f}"
                   f"   {QP[k] / b:.2f}")
    a, m = flow_at(93.0, g), flow_at(93.0, Y)
    ends = [flow_at(93.0, new[f"air|{k}"], QP[k] * np.array(MORE))
            for k in (1, 2)]
    feed = float(np.interp(m, QP[1:3], FEED[1:3]))
    b = float(np.interp(feed, FEED[1:3], ends))
    out.append(f"93.0    {m:.2f}               {a:.2f}   {m / a:.2f}"
               f"                {feed:.1f}  {b:.2f}   {m / b:.2f}")
    out += ["", "feed 16, product 1.2: purity, recovery, N2, O2, Ar %"]
    for k in ("as stored", "37 C", "no argon"):
        out.append(f"{k:10s}" + " ".join(
            f"{v:6.2f}" for v in new[f"special|{k}"]))
    return out


def fits_with_stated_feed(new):
    """The fits of lesson h again, with the feed that the paper states."""
    out = ["", "the same fits with 16 L/min of feed at every point",
           "constant  multiplier  rms at the 3  rms at the 4  hospital bed"]
    base = new["hospital"][0][0]
    for k, m, bed in zip(new["names"], new["best"], new["hospital"]):
        p = new["none|1.0"] if k == "none" else predict(new, k, m)
        out.append(f"{k:8s}  {m:.3f}       {bias(p[FIT], Y[FIT])[1]:.2f}"
                   f"          {bias(p[TEST], Y[TEST])[1]:.2f}          "
                   f"{bed[0] / base - 1:+.3f}  steady {bool(bed[2])}")
        out.append("          " + " ".join(f"{v:6.2f}" for v in p))
    return out


def grid_rows():
    out = []
    with open(GRID_FILE, encoding="utf-8") as fh:
        for line in fh.read().splitlines()[1:]:
            if line.split()[0].isdigit():
                out.append([float(v) for v in line.split()[:3]])
    return out


def cosine(a, b):
    """+1 or -1: the two constants change the results in one pattern."""
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main():
    rows = grid_rows()
    table("ch17-grid", ("cells", "recovery"), [r[:2] for r in rows])
    psi = {int(r[0]): r[1] for r in rows}
    out = []
    for n in ((15, 30, 60), (10, 20, 40)):
        ratio, end = richardson(*[psi[k] for k in n])
        out.append(f"cells {n}: 2^p = {ratio:.2f}, p ="
                   f" {np.log2(ratio):.2f}, limit {end:.2f} %")
    sweep = json.load(open(os.path.join(HERE, "base_sweeps.json")))
    for d in (0.1, 0.05, 0.025):
        r = sweep[f"step||{d}"]
        out.append(f"largest step {d} s: recovery {100 * r['recovery']:.3f}"
                   f" %, product {r['product']:.4f}")
    write_output(__file__, "f_grid", out)

    runs = np.load(os.path.join(HERE, "sun_cases.npz"))
    new = np.load(os.path.join(HERE, "sun_feed.npz"))
    f = runs["none|1.0"]
    table("ch17-sun", ("qp", "measured", "computed", "stated"),
          zip(QP, Y, f, new["none|1.0"]))
    mean, rms = bias(f, Y)
    out = [f"mean difference {mean:+.2f}, rms {rms:.2f} points",
           "same purity:  flow L/min          recovery %",
           "purity  measured  computed ratio  measured computed ratio"]
    for k in (1, 2, 3, 4):
        q = flow_at(Y[k], f)
        feed = np.interp(q, QP, FEED)
        a = 100 * QP[k] * Y[k] / 100 / FEED[k] / Y_FEED
        b = 100 * q * Y[k] / 100 / feed / Y_FEED
        out.append(f"{Y[k]:.1f}     {QP[k]:.1f}      {q:.2f}     "
                   f"{q / QP[k]:.2f}    {a:.1f}     {b:.1f}    {b / a:.2f}")
    out += compare_feeds(f, new) + [
        "", "steadiness, tested as in psa/validate_sun.py"]
    for name, z in (("sun_cases", runs), ("sun_feed", new)):
        n, bad, halves, stored = z["steady"]
        out.append(f"{name}: {n:.0f} runs, not steady {bad:.0f}, at most"
                   f" {halves:.0f} half cycles")
        out.append(f"  stored in a cycle: at most {stored:.1e} of the feed")
    write_output(__file__, "g_compare", out)

    names = [k for k in GRID if k != "none"]
    out = ["one constant fitted to the flows 1.0, 1.4 and 1.8 L/min",
           "constant  multiplier (s.d.)   rms at the 3   rms at the 4"
           "   mean of the 4"]
    m0, r0 = bias(f[FIT], Y[FIT]), bias(f[TEST], Y[TEST])
    out.append(f"none      1                   {m0[1]:.2f}           "
               f"{r0[1]:.2f}           {r0[0]:+.2f}")
    curves, slopes = [QP, Y, f], {}
    for k in names:
        m, _, _ = fit(runs, k)
        p = predict(runs, k, m)
        a, b = bias(p[FIT], Y[FIT]), bias(p[TEST], Y[TEST])
        h = 1.05                       # slope dy/dln(m) at the best fit
        J = (predict(runs, k, m * h) - predict(runs, k, m / h))[FIT] / (
            2 * np.log(h))
        sd = np.sqrt(((p - Y)[FIT]**2).sum() / 2 / (J**2).sum())
        out.append(f"{k:8s}  {m:.3f} ({100 * sd:.0f} %)        "
                   f"{a[1]:.2f}           {b[1]:.2f}           {b[0]:+.2f}")
        curves.append(p)
        slopes[k] = J
    table("ch17-fits", ("qp", "measured", "none", *names), zip(*curves))
    out.append("change of the three purities for 1 % more of the constant")
    for k, J in slopes.items():
        out.append(f"{k:8s} " + " ".join(f"{v / 100:+.4f}" for v in J))
    for a, b in (("Pe", "rate"), ("Pe", "bO"), ("rate", "bO")):
        out.append(f"cosine {a}, {b}: {cosine(slopes[a], slopes[b]):+.3f}")
    out.append("purities at the seven flows")
    for k, c in zip(("measured", "none", *names), curves[1:]):
        out.append(f"{k:9s}" + " ".join(f"{v:6.2f}" for v in c))
    for k in names:
        for x in GRID[k]:
            out.append(f"{k} x {x:<5}" + " ".join(
                f"{v:6.2f}" for v in runs[f"{k}|{x}"]))
    if "hospital" in runs:
        out += ["", "the same constant in the hospital bed, 93 % O2",
                "constant  multiplier  product  recovery  against none"]
        base = runs["hospital"][0]
        for k, m, r in zip(runs["names"], runs["best"], runs["hospital"]):
            out.append(f"{k:8s}  {m:.3f}       {r[0]:.3f}    "
                       f"{100 * r[1]:.1f}      {r[0] / base[0] - 1:+.3f}"
                       f"  steady {bool(r[2])}")
    p, q = runs["Pe|0.5"][FIT], runs["Pe|0.7"][FIT]
    J, gap = (q - p) / np.log(0.7 / 0.5), Y[FIT] - p
    step = (J @ gap) / (J @ J)
    out += ["", "one step by hand, Pe from 0.5: J "
            + " ".join(f"{v:.2f}" for v in J) + ", y - f "
            + " ".join(f"{v:+.2f}" for v in gap),
            f"  step {step:.3f}, new multiplier {0.5 * np.exp(step):.3f}"]
    write_output(__file__, "h_calibrate", out + fits_with_stated_feed(new))


if __name__ == "__main__":
    main()
