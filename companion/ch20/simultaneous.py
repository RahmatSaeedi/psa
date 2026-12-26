"""Chapter 20: the statistics of simultaneous oxygen use, and the reading of demand records.

    python companion/ch20/simultaneous.py

Every formula of the lessons is a short function; main() prints the numbers of the text.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, write_output  # noqa: E402

DATA = os.path.join(ROOT, "diagrams", "data")


# [start: counts]
def binomial(beds, a):
    """P(X = j), j = 0..beds: each bed uses oxygen with probability a."""
    return [math.comb(beds, j) * a**j * (1 - a)**(beds - j) for j in range(beds + 1)]


def poisson(m, top):
    """P(X = j), j = 0..top, for a mean of m simultaneous users."""
    p = [math.exp(-m)]
    for j in range(1, top + 1):
        p.append(p[-1] * m / j)
    return p


def exceed(p, j):
    """P(X > j)."""
    return 1 - sum(p[:j + 1])


def level(p, x):
    """Smallest j with P(X > j) <= x."""
    return next(j for j in range(len(p)) if exceed(p, j) <= x)
# [end: counts]


def moments(p):
    m = sum(j * q for j, q in enumerate(p))
    return m, sum((j - m)**2 * q for j, q in enumerate(p))


# [start: flows]
def convolve(p, q):
    out = [0.0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                out[i + j] += x * y
    return out


def total_flow(count, one, top):
    """P(total flow = i steps): `count` = P(X = j), `one` = P(flow of one patient)."""
    out, power = [0.0] * (top + 1), [1.0]
    for pj in count:
        for i, x in enumerate(power[:top + 1]):
            out[i] += pj * x
        power = convolve(power, one)[:top + 1]
    return out
# [end: flows]


def combine(values):
    """Weighted mean of (value, standard uncertainty) with least variance."""
    w = [1 / u**2 for _, u in values]
    return sum(x * v for x, (v, _) in zip(w, values)) / sum(w), 1 / math.sqrt(sum(w))


def tail(kappa):
    """Area of the normal curve to the right of kappa."""
    return 0.5 * math.erfc(kappa / math.sqrt(2))


# [start: cylinder]
def oxygen_z(p):
    """Compressibility factor at 20 C and absolute pressure p (bar), from the NIST isotherm."""
    if p == 0:
        return 1.0
    path = os.path.join(ROOT, "companion", "ch02", "nist_oxygen_20c.csv")
    with open(path, encoding="utf-8") as fh:
        rows = [(float(r["pressure_bar"]), float(r["density_mol_per_L"])) for r in csv.DictReader(fh)]
    (a, x), (b, y) = next((u, v) for u, v in zip(rows, rows[1:]) if u[0] <= p <= v[0])
    c = x + (y - x) * (p - a) / (b - a)                       # mol/L
    return p * 1e5 / (1000 * c * constant("gas_constant") * 293.15)


def cylinder(litres, p1, p2, real=True):
    """Nm3 used from a cylinder at 20 C between two absolute pressures (bar)."""
    z1, z2 = (oxygen_z(p1), oxygen_z(p2)) if real else (1, 1)
    return litres / 1000 * 273.15 / (1.01325 * 293.15) * (p1 / z1 - p2 / z2)
# [end: cylinder]


def mean_error(m, tau, duration):
    """Relative standard uncertainty of the mean number of users, measured over `duration`."""
    k = duration / tau
    return math.sqrt(2 / (m * k) * (1 - (1 - math.exp(-k)) / k))


def day():
    with open(os.path.join(HERE, "leicester_day.csv"), encoding="utf-8") as fh:
        rows = [r for r in csv.reader(fh) if r and not r[0].startswith("#")][1:]
    return [float(r[0]) for r in rows], [float(r[1]) for r in rows]


def window_peak(flow, n):
    """Largest mean over n consecutive samples (the day is not wrapped around)."""
    return max(sum(flow[i:i + n]) / n for i in range(len(flow) - n + 1))


def above(flow, limit, minutes=10):
    """Volume (m3) that flows above `limit` (L/min)."""
    return sum(max(f - limit, 0) for f in flow) * minutes / 1000


def save(name, head, rows):
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(head + "\n" + "\n".join(",".join(f"{x:.6g}" for x in r) for r in rows) + "\n")


def lesson_a():
    t, f = day()
    mean = sum(f) / len(f)
    save("ch20-day.csv", "hour,flow", zip(t, f))
    w = [(1, "10 min"), (6, "1 h"), (18, "3 h"), (36, "6 h"), (72, "12 h"), (144, "24 h")]
    save("ch20-window.csv", "hours,peak", [(n / 6, window_peak(f, n)) for n in range(1, 145)])
    corr = 273.15 / 293.15
    return [f"mean {mean:.0f}, largest {max(f):.0f} at {t[f.index(max(f))]:.1f} h, smallest {min(f):.0f}"
            f" at {t[f.index(min(f))]:.1f} h (L/min)",
            f"volume of the day {mean * 1440 / 1000:.0f} m3; mean/peak {mean / max(f):.3f};"
            f" peak/mean {max(f) / mean:.3f}",
            *[f"largest mean over {s}: {window_peak(f, n):.0f} L/min" for n, s in w],
            f"volume above 650 L/min: {above(f, 650):.2f} m3; above 600: {above(f, 600):.2f};"
            f" hours above 600: {sum(x > 600 for x in f) / 6:.1f}",
            f"20 C to 0 C: factor {corr:.4f}; 1 L/min at 20 C = {0.06 * corr:.5f} Nm3/h;"
            f" 1000 L/min = {60 * corr:.1f} Nm3/h"]


def lesson_b():
    a, b = 40 * 3 * 1440, 3.2 * 12 * 1440
    v, t = (40 + 3.2) / 2, (3 + 12) / 2
    return [f"65 per year x 3.5 d / 365 = {65 * 3.5 / 365:.2f}",
            f"high flow {a} L, ventilator {b:.0f} L, mean {(a + b) / 2000:.0f} m3;"
            f" {v:.1f} L/min x {t} d = {v * t * 1.44:.0f} m3; ratio {v * t * 2880 / (a + b):.2f}",
            f"28 x 0.80 x 0.25 = {28 * .8 * .25:.1f}"]


def lesson_c():
    n, a = 28, 0.25
    p = binomial(n, a)
    m, v = moments(p)
    rule = 10 + (n - 1) * 6 / 4
    aa = next(k / 1000 for k in range(1, 400) if exceed(binomial(n, k / 1000), 8) > 0.01) - 0.001
    save("ch20-binomial.csv", "j,p", list(enumerate(p))[:18])
    rows = []
    for b in (4, 10, 28, 60, 200, 1000):
        q = binomial(b, a)
        rows.append((b, b * a, level(q, .01), level(q, .01) / b, level(q, .01) / (b * a)))
    save("ch20-share.csv", "beds,ratio", [(b, level(binomial(b, a), .01) / b) for b in
                                          (4, 6, 8, 12, 16, 20, 28, 40, 60, 80, 120, 200, 300, 500, 1000)])
    return [f"normal level per bed, 200 beds: {.25 + 2.326 * math.sqrt(.1875 / 200):.3f}",
            f"P(14), Poisson of mean 7: {poisson(7, 14)[14]:.4f}",
            f"approximate error of a 14-day mean, m = 38, tau = 4 d: {math.sqrt(8 / 38 / 14):.3f}",
            f"normal tail beyond 1.645, 2, 2.326: {tail(1.645):.4f}, {tail(2):.4f}, {tail(2.326):.4f}",
            f"28 beds, exact P(j)/P(j-1) at j = 9: {p[9] / p[8]:.3f}, normal exp(-1.5/s^2): {math.exp(-1.5 / v):.3f}",
            f"5 beds, a = 1/4: P(X > 3) = {exceed(binomial(5, a), 3):.4f}, level {level(binomial(5, a), .01)}",
            f"ward rule of 2026: 15 + 27*6 = {15 + 27 * 6} L/min, {(15 + 27 * 6) / rule:.1f} times the rule of 2012;"
            f" all beds {28 * 6}",
            f"3 beds, a = 1/4: {[round(x, 4) for x in binomial(3, .25)]}",
            f"28 beds, a = 1/4: mean {m:.3f}, variance {v:.3f}, sd {math.sqrt(v):.3f}",
            f"P(7) {p[7]:.3f}; P(28) {p[28]:.1e}",
            *[f"P(X > {j}) = {exceed(p, j):.4f}" for j in range(6, 15)],
            f"level exceeded at most 1 %: {level(p, .01)} beds = {6 * level(p, .01)} L/min",
            f"ward rule 10 + 27*6/4 = {rule} L/min = {rule / 6:.2f} beds at 6 L/min;"
            f" exceeded with X > 8: {exceed(p, 8):.3f}",
            f"largest a for which X > 8 has at most 1 %: {aa:.3f}",
            "beds   mean   1% level   level/beds   level/mean",
            *[f"{b:5d} {mm:6.1f} {l:8d} {s:11.3f} {r:11.2f}" for b, mm, l, s, r in rows]]


def lesson_d():
    out = []
    n, m = 28, 7
    b, p = binomial(n, .25), poisson(m, 40)
    out += [f"mean 7: 1% level Poisson {level(p, .01)}, binomial of 28 beds {level(b, .01)}",
            f"  P(X > 12): Poisson {exceed(p, 12):.4f}, 280 beds {exceed(binomial(280, .025), 12):.4f},"
            f" 28 beds {exceed(b, 12):.4f}",
            f"  P(X > 13): Poisson {exceed(p, 13):.4f}, 280 beds {exceed(binomial(280, .025), 13):.4f},"
            f" 28 beds {exceed(b, 13):.4f}",
            "  j  binomial 28  binomial 280  Poisson"]
    c = binomial(280, .025)
    out += [f" {j:2d} {b[j]:11.4f} {c[j]:12.4f} {p[j]:10.4f}" for j in (0, 3, 5, 7, 9, 11, 13)]
    save("ch20-poisson.csv", "j,b,p", [(j, b[j], p[j]) for j in range(18)])
    # length of an exceedance: P(X >= j) / (rate of upward crossings = lam P(j-1))
    tau = 4.0
    lam = m / tau
    j = level(p, .01) + 1
    up = lam * p[j - 1]
    out += [f"tau = {tau} d, lam = {lam} per d; X >= {j}: share {exceed(p, j - 1):.5f} ="
            f" {8760 * exceed(p, j - 1):.0f} h/yr",
            f"  upward crossings per year {365 * up:.2f}; mean length {24 * exceed(p, j - 1) / up:.1f} h"]
    # Bradley et al. 2014, scenario 1
    lamb, H, P, D, T = 500, .13, .45, 4, 3.5
    mean = lamb * H * T / 365
    out.append(f"Bradley: {lamb * H:.0f} patients per year; mean users {mean:.3f}")
    one = [0.0] + poisson(1, 30)                      # 0.5 L/min times (1 + Poisson(1))
    for name, share, months, paper in (("high", P, D, 43.8), ("low", 1 - P, 12 - D, 29.3)):
        ms = lamb * H * share / (months * 365 / 12) * T
        d = total_flow(poisson(ms, 25), one, 60)      # steps of 0.5 L/min
        lim = mean * 1.0
        out.append(f"  {name}: m = {ms:.3f}; P(0) {d[0]:.3f}; P(0.5 L/min) {d[1]:.3f};"
                   f" above the mean {100 * (d and sum(q for i, q in enumerate(d) if i / 2 > lim)):.1f} %"
                   f" (paper {paper} %)")
    return out


def lesson_e():
    out = ["one patient: 5 L/min (60 %), 10 (30 %), 30 (10 %)"]
    kinds = [(5, .6), (10, .3), (30, .1)]
    v1 = sum(v * q for v, q in kinds)
    v2 = sum(v * v * q for v, q in kinds)
    m = 7
    out += [f"  mean {v1} L/min, mean square {v2}, rms {math.sqrt(v2):.2f}",
            f"  m = 7: mean {m * v1:.1f}, sd {math.sqrt(m * v2):.1f} L/min;"
            f" equal flows would give {v1 * math.sqrt(m):.1f}",
            "  share of variance: " + ", ".join(f"{v} L/min {100 * v * v * q / v2:.0f} %" for v, q in kinds)]
    one = [0, .6, .3, 0, 0, 0, .1]
    d = total_flow(poisson(m, 40), one, 150)
    q = level(d, .01) * 5
    s = math.sqrt(m * v2)
    out += [f"  exact 1% level {q} L/min; normal {m * v1 + 2.326 * s:.0f}; (level-mean)/sd"
            f" {(q - m * v1) / s:.2f}"]
    # five wards
    d5 = total_flow(poisson(5 * m, 90), one, 400)
    q5 = level(d5, .01) * 5
    out += [f"five such wards: mean {5 * m * v1:.0f}, sd {s * math.sqrt(5):.0f}, exact 1% {q5},"
            f" normal {5 * m * v1 + 2.326 * s * math.sqrt(5):.0f}; sum of five levels {5 * q};"
            f" diversity factor {5 * q / q5:.2f}, coincidence {q5 / (5 * q):.2f}"]
    f1 = m * v1 + 2.326 * s
    out.append(f"normal diversity factor of five wards: {f1:.1f} / {m * v1 + 2.326 * s / math.sqrt(5):.1f}"
               f" = {f1 / (m * v1 + 2.326 * s / math.sqrt(5)):.2f}")
    save("ch20-ward.csv", "flow,p", [(5 * i, x) for i, x in enumerate(d[:41])])
    # common factor: mean 1, relative sd g
    r = math.sqrt(v2) / v1
    out.append(f"relative sd of one ward {r / math.sqrt(m):.3f} (r = {r:.3f})")
    out.append("wards   independent   with common factor 15 %")
    rows = []
    for w in (1, 2, 5, 10, 20, 50, 100):
        ind = r / math.sqrt(m * w)
        cor = math.sqrt(ind**2 * (1) + .15**2)
        rows.append((w, ind, cor))
        out.append(f"{w:5d} {ind:12.3f} {cor:16.3f}")
    save("ch20-relative.csv", "wards,ind,common", rows)
    return out


def lesson_h():
    out = []
    ideal = cylinder(50, 151, 11, real=False)
    gas, full = cylinder(50, 151, 11), cylinder(50, 151, 0)
    out += [f"one 50 L cylinder, 150 to 10 bar gauge: full {full:.3f} Nm3, used {gas:.3f} Nm3,"
            f" Z {oxygen_z(151):.4f} and {oxygen_z(11):.4f}; ideal gas {ideal:.3f} Nm3,"
            f" {100 * (1 - ideal / gas):.1f} % less than real;"
            f" ratio {full / gas:.3f}"]
    # differencing a tank level
    for dt, name in ((60, "1 h"), (1440, "24 h"), (10080, "7 d")):
        out.append(f"tank content known to 5 m3: flow over {name}: u = {math.sqrt(2) * 5000 / dt:.1f} L/min")
    need = (4500 + 570) / 2 * 60 / math.sqrt(2) / 1000
    out.append(f"-4500 instead of 570 L/min as two standard uncertainties: u_V = {need:.0f} m3"
               f" = {100 * need / 22482:.2f} % of the tank (22482 m3), {need / 5:.0f} times 5 m3")
    rec = (10.4, .5)
    met = (11.6, .8)
    d = (met[0] - rec[0]) / math.hypot(met[1], rec[1])
    out += [f"records {rec}, meter {met}: difference/uncertainty {d:.2f};"
            " weighted mean {:.2f}, u {:.2f}".format(*combine([rec, met]))]
    b = (14.8, .8)
    out += [f"records {rec}, meter {b}: difference/uncertainty {(b[0] - rec[0]) / math.hypot(b[1], rec[1]):.2f}"]
    # the paper states its volumes at 25 C, 101.32 kPa; changed here to 0 C
    p15, p50, p85, mean, sd = (x * 273.15 / 298.15 for x in (124.65, 324.77, 628.72, 348.26, 182.29))
    c = 8760
    for td in (14, 90, 365):
        out.append(f"mean of {td} days, m = 38, tau = 4 d: relative u {mean_error(38, 4, td):.3f}")
    out += [f"cylinders: 420 a month x {gas:.3f} = {420 * gas:.0f} Nm3 = {420 * gas / 720:.2f} Nm3/h"]
    out += ["Spanish hospitals, Nm3 per bed per year -> 200 beds, Nm3/h: "
            + ", ".join(f"{x:.0f} -> {200 * x / c:.1f}" for x in (p15, p50, mean, p85)),
            f"  sd/mean {sd / mean:.2f}; P85/P15 {p85 / p15:.2f}",
            f"  WHO sample: 75*10 + 25*30 = {75 * 10 + 25 * 30} L/min = {1.5 * 60:.0f} m3/h"]
    return out


def fold(lines):
    """Break long lines so that they fit the printed page."""
    return [t for s in lines for t in (textwrap.wrap(s, 76, subsequent_indent="    ",
            drop_whitespace=False) if len(s) > 78 else [s])]


def main() -> None:
    write_output(__file__, "a_day", fold(lesson_a()))
    write_output(__file__, "b_little", fold(lesson_b()))
    write_output(__file__, "c_binomial", fold(lesson_c()))
    write_output(__file__, "d_poisson", fold(lesson_d()))
    write_output(__file__, "e_flows", fold(lesson_e()))
    write_output(__file__, "g_records", fold(lesson_h()))


if __name__ == "__main__":
    main()
