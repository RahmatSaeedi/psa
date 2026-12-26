"""Chapter 30: every number of the text, and the data of the figures.

    python companion/ch30/ch30_numbers.py
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import publish, read, write_output  # noqa: E402
from ch30 import ch30_pipeline as p  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")
Q = p.section_flows()
OFFER, CHOICE = [22] * 5, [42, 35, 35, 35, 28]
RING = [(45, .0326), (45, .0326), (60, .0326), (110, .0326)]


def table(name, head, rows):
    with open(os.path.join(DATA, f"ch30-{name}.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows([[f"{x:.5g}" if isinstance(x, float) else x for x in r] for r in rows])


def bar(x):
    return x / 1e5


def flows():
    out = [f"M = {p.M*1000:.3f} g/mol, density at 20 C, 101.325 kPa: {p.RHO_B:.4f} kg/m3"]
    for n in (p.WARDS, p.FAMILY, ["emergency"], p.WARDS + p.FAMILY,
              p.WARDS + p.FAMILY + ["emergency"]):
        m, l = p.level(n)
        out.append(f"{'+'.join(n):58s} {m:6.1f} {l:6.1f}")
    out.append("the same for two wards apart: " + ", ".join(
        f"{n} {p.level([n])[1]:.1f}" for n in p.WARDS))
    out += [f"{k:3s} {v:7.1f} L/min  {p.demand.nm3h(v):5.1f} Nm3/h" for k, v in Q.items()]
    branches = p.THEATRE + p.level(["emergency"])[1] + p.level(p.FAMILY)[1] + p.level(p.WARDS)[1] + 700
    out.append(f"sum of the design flows of the branches {branches:.1f}, main {Q['M1']:.1f}")
    out.append(f"supply line with 25 %: {1.25*Q['M1']:.0f} L/min")
    return out


def line(sizes, p_set=p.P_SET):
    out, at = [], p_set
    for (n, l), s, after in zip(p.PATH, sizes, p.along(sizes, Q, p_set)):
        g, re = p.flux(Q[n], p.BORE[s])
        rho = (at + p.PATM) * p.M / (p.R * p.TB)
        f = p.friction(re, p.ROUGH / p.BORE[s])
        simple = p.drop(at + p.PATM, l, p.BORE[s], Q[n])
        out.append(f"{n:3s} {l:4d} m {s:3d} mm q {Q[n]:6.1f} v {g/rho:5.2f} m/s Re {re:7.0f} f {f:.4f}"
                   f" drop {bar(at-after):.4f} ({bar(simple):.4f}) p {bar(after):.4f}")
        at = after
    end = p.along(sizes, Q, p_set)[-1]
    return out + [f"last 5 m, 15 mm: {bar(at-end):.4f}; at the bed {bar(end):.4f} bar gauge"]


def sizing():
    out = ["offer, 22 mm"] + line(OFFER) + ["28 mm"] + line([28] * 5) + ["choice"] + line(CHOICE)
    total = sum(l for _, l in p.PATH)
    grad = p.LOSS / total
    out.append(f"path {total} m; allowed {grad:.1f} Pa per metre of path, "
               f"{grad/p.FITTINGS:.1f} per metre of equivalent length")
    for n, _ in p.PATH:
        d = p.bore_needed(p.P_SET + p.PATM, grad, Q[n])
        out.append(f"  {n}: {d*1000:.2f} mm")
    d = p.bore_needed(p.P_SET + p.PATM, grad, 1.25 * Q["M1"])
    out.append(f"  M1 with 25 %: {d*1000:.2f} mm")
    q1 = Q["M1"]
    one = p.drop(5.1009e5, 120, .0202, q1)
    out.append(f"M1 in 22 mm: {one:.0f} Pa; 28: {p.drop(5.1009e5,120,.0262,q1):.0f}; "
               f"35: {p.drop(5.1009e5,120,.0326,q1):.0f}; 42: {p.drop(5.1009e5,120,.0396,q1):.0f}")
    lo, hi = 1.0, 5.0
    for _ in range(60):
        k = (lo + hi) / 2
        ok = p.P_SET - p.along(CHOICE, {n: v * k for n, v in Q.items()})[-1] < p.LOSS
        lo, hi = (k, hi) if ok else (lo, k)
    out.append(f"all flows of the choice times {lo:.3f} use the whole 0.2 bar: main {lo*q1:.0f} L/min")
    lo, hi = .3, 1.0
    for _ in range(60):
        k = (lo + hi) / 2
        ok = p.along(OFFER, {n: v * k for n, v in Q.items()})[-1] > p.P_MIN
        lo, hi = (k, hi) if ok else (lo, k)
    out.append(f"offer keeps 3.7 bar up to {lo:.3f} of the design flows: main {lo*q1:.0f} L/min")
    ls = [l for _, l in p.PATH]
    qs = [Q[n] for n, _ in p.PATH]
    even = sum(l * q**.4 for l, q in zip(ls, qs)) * sum(ls)**.2
    best = sum(l * q**(1/3) for l, q in zip(ls, qs))**1.2
    out.append(f"sum of L D: best rule / equal gradient {best/even:.5f}")
    rows, x = [], 0
    ps = [[p.P_SET] + p.along(s, Q)[:-1] for s in (OFFER, [28] * 5, CHOICE)]
    for i in range(6):
        rows.append([x] + [bar(c[i]) for c in ps])
        x += p.PATH[i][1] if i < 5 else 0
    table("path", ["x", "offer", "mid", "choice"], rows)
    return out


def published():
    """Darcy with Colebrook against the printed medical-air table (SHTM 2012, G1)."""
    tab = {15: (391, 572, 711), 22: (1135, 1656, 2053), 28: (2283, 3320, 4109),
           35: (4096, 5943, 7344), 42: (6883, 9963, 12290)}
    out, ratios = ["mm: calculated / printed drop at 7, 14, 21 kPa, 15.24 m, medical air"], []
    m_air, mu_air = 0.028965, 1.82e-5
    for s, qs in tab.items():
        d, row = p.BORE[s], []
        for dp, q in zip((7, 14, 21), qs):
            g = p.PB * m_air / (p.R * p.TB) * q / 60000 / (math.pi * d * d / 4)
            f = p.friction(g * d / mu_air, p.ROUGH / d)
            p1 = 400e3 + p.PB
            p2 = math.sqrt(p1**2 - f * 15.24 / d * g * g * p.R * p.TB / m_air)
            row.append((p1 - p2) / 1000 / dp)
        ratios += row
        out.append(f"{s}: " + " ".join(f"{x:.3f}" for x in row))
    out.append(f"range {min(ratios):.3f} to {max(ratios):.3f}")
    return out


def loops():
    loads = [p.level(p.FAMILY)[1], p.level(p.WARDS)[1], 700.0]
    j1 = p.along(CHOICE, Q)[0]
    out = [f"node 0 (J1) {bar(j1):.4f} bar; loads " + " ".join(f"{x:.1f}" for x in loads)]
    rows = []
    for cut in (None, 0, 1, 2, 3):
        q = p.ring(RING, loads, cut)
        ps = p.ring_pressures(j1, RING, q, cut)
        out.append(f"cut {cut}: flows " + " ".join(f"{x:7.1f}" for x in q)
                   + "  p " + " ".join(f"{bar(x):.4f}" for x in ps))
        rows.append(bar(ps[2]))
    bed = [math.sqrt((x * 1e5 + p.PATM)**2 - p.squares(25, .0262, 600) - p.squares(5, .0136, 60))
           - p.PATM for x in rows]
    out.append("at the bed: " + " ".join(f"{bar(x):.4f}" for x in bed))
    small = [(l, .0262) for l, _ in RING]
    for cut in (None, 0, 3):
        x = p.ring_pressures(j1, small, p.ring(small, loads, cut), cut)[2]
        x = math.sqrt((x + p.PATM)**2 - p.squares(25, .0262, 600) - p.squares(5, .0136, 60)) - p.PATM
        out.append(f"ring of 28 mm, cut {cut}: bed {bar(x):.4f}")
    single = p.ring([(100, .0326), (100, .0326)], [700.0])
    a = p.squares(100, .0326, 700)
    b = p.squares(100, .0326, single[0])
    out.append(f"one load half way: each side {single[0]:.0f}; drop {b/a:.3f} of the single pipe")
    q = p.ring([(150, .0326), (110, .0326)], [700.0])
    out.append(f"one load of 700, sides 150 and 110 m: {q[0]:.1f} and {-q[1]:.1f}")
    return out, [bar(x) for x in bed]


def sources(bed):
    loss = p.P_SET - min(bed) * 1e5        # worst single cut
    out = [f"loss normal {bar(p.P_SET)-bed[0]:.4f}, worst cut {bar(loss):.4f}"]
    for name, x in (("choice, worst cut", loss), ("offer", p.P_SET - p.along(OFFER, Q)[-1])):
        low = p.P_MIN + x + .15e5
        high = p.P_SET - .2e5
        out.append(f"{name}: second set point from {bar(low):.3f} to {bar(high):.3f}")
    for n in (1, 2, 3):
        out.append(f"{n} sources: first set point at least "
                   f"{bar(p.lowest_first_set(n, loss, .1e5, .05e5, .1e5)):.3f}")
    return out


def times():
    main = p.volume([(120, 42), (45, 35), (45, 35), (60, 35), (110, 35), (25, 28)])
    zone = p.volume([(25, 28), (50, 15)])
    out = [f"pipe volume {main*1000:.1f} L; zone of intensive care {zone*1000:.1f} L"]
    out.append(f"plant stops, 4.2 to 3.7 bar at {Q['M1']:.0f}: "
               f"{p.fall_time(main, 4.2e5, 3.7e5, Q['M1']):.1f} s")
    out.append(f"zone closed at 150 L/min: 4.1 to 3.8 {p.fall_time(zone, 4.1e5, 3.8e5, 150):.2f} s, "
               f"4.1 to 3.7 {p.fall_time(zone, 4.1e5, 3.7e5, 150):.2f} s")
    need = p.PB * 150 / 60000 * 60 / .4e5
    out.append(f"volume for 60 s at 150 L/min and 0.4 bar: {need*1000:.0f} L")
    return out, main, zone


def tests(main):
    pt = 1000e3 + p.PATM
    out = [f"test 1000 kPa gauge: absolute {pt/1000:.2f} kPa; dP/dT {pt/p.TB:.0f} Pa/K; "
           f"0.2 kPa = {200/(pt/p.TB)*1000:.1f} mK"]
    out.append(f"leak for 0.2 kPa in 2 h, {main*1000:.0f} L: {p.leak(main, pt, 293.15, pt-200, 293.15, 7200):.3f} L/h")
    p2 = pt * 292.65 / 293.15
    out.append(f"tight pipe cooled 0.5 K: falls {(pt-p2)/1000:.3f} kPa; looks like "
               f"{p.leak(main, pt, 293.15, p2, 293.15, 7200):.2f} L/h")
    out.append(f"HTM example 14 bar gauge, 13 to 17 C: {15.01325*290.15/286.15-1.01325:.3f} bar gauge")
    for u in (0.05, 0.5):
        g = main * p.TB / p.PB * math.sqrt(2) * pt / 293.15 * math.sqrt((50 / pt)**2 + (u / 293.15)**2)
        out.append(f"u(P) 50 Pa, u(T) {u} K: smallest visible leak times hours {2*g*1000:.2f} L")
    n = p.sweeps(0, .93, .90)
    out.append(f"purge 0 to 0.90 with 0.93: {n:.3f} volumes; free gas at 4.0 bar gauge "
               f"{n*main*1000*(4e5+p.PATM)/p.PB:.0f} L")
    out.append(f"shield gas 0.209 to 0.001: {p.sweeps(.209, 0, .001):.2f} volumes; "
               f"28 mm, 20 m: {p.volume([(20,28)])*1000:.1f} L, at 10 L/min "
               f"{p.sweeps(.209,0,.001)*p.volume([(20,28)])*100:.1f} min")
    rows = [[t, pt * t / 100 / 293.15 / 1000] for t in range(-100, 101, 10)]
    table("temperature", ["dt", "tight"], [[r[0] / 100, r[1]] for r in rows])
    return out


def checks():
    """Small numbers of the text, self-tests and answers, each from its formula."""
    end = p.along(OFFER, Q)[-1]
    diff = (bar(p.P_SET + p.PATM))**2 - bar(end + p.PATM)**2
    out = [f"offer: P1^2 - P2^2 = {diff:.2f} bar2; set point for 3.7 at the bed "
           f"{math.sqrt(4.6009**2 + diff) - .9009:.2f} bar gauge"]
    out.append(f"ratio of losses 1/0.87 = {1/.87:.2f}; bore {(1/.87)**.2*p.bore_needed(p.P_SET+p.PATM, 67.8, 1.25*Q['M1'])*1000:.1f} mm")
    out.append(f"log term {2*math.log(5.1009/(3.6433+.9009)):.2f} against {.0199*156/.0202:.0f}")
    out.append(f"split of 700, sides 150 and 110 m, f constant: {700/(1+math.sqrt(150/110)):.0f}")
    out.append(f"after one volume change {.93*(1-math.exp(-1)):.2f}; reading 0.75 after {p.sweeps(0,.93,.75):.2f}")
    out.append(f"oxygen 93 / nitrogen molar mass {p.M*1000/28.0134:.2f}; test 450 kPa, 0.5 K: {540*.5/293:.2f} kPa")
    f = [60*x*x + 80*(x-200)**2 - 100*(500-x)**2 for x in (270, 280)]
    out.append(f"example 2: root by proportion {270 - 10*f[0]/(f[1]-f[0]):.1f}; "
               f"normal {60*276**2:.3g}, cut {100*500**2+80*200**2:.3g}")
    out.append(f"ex 7: alarm {3.7+5*.3/7.1:.2f} bar; ex 5: {160*420**2/(90*240**2):.1f} times")
    out.append(f"after the second source at full flow: {3.95-.1-.05-.0804:.2f} bar at the bed")
    two = [a for a in p.demand.AREAS if a.name in p.WARDS]     # both 5 L/min
    dist = [1.0]
    for a in two:
        prob = p.demand.probability(a, True)
        for _ in range(a.beds):
            dist = [(dist[k] if k < len(dist) else 0) * (1 - prob)
                    + (dist[k - 1] * prob if k else 0) for k in range(len(dist) + 1)]
    over = sum(d for k, d in enumerate(dist) if 5 * k > p.level(p.WARDS)[1])
    out.append(f"exact share of time above the level of the two wards: {100*over:.1f} %")
    g, re = p.flux(300, .0204)
    out.append(f"ex 4: Re {re:.3g}, f {p.friction(re, p.ROUGH/.0204):.4f}")
    return out


def project():
    """The network of the project design (companion/design/hospital.py)."""
    from design import hospital as h
    k = h.GROWTH
    first, grown, out = (h.loss(c)[0] for c in ("first", "design", "outbreak"))
    most = h.window(0)[1] - h.window(0)[0]
    kmax = (most / first)**(1 / 1.8)
    lines = [f"growth {k:.4f}; k^1.8 {k**1.8:.3f}; loss {first:.3f} -> {grown:.3f} "
             f"(ratio {grown/first:.3f}); outbreak {out:.3f} bar"]
    lines += [f"{c:9} main {h.flows(c)[0]:.0f} L/min; worst branch {h.loss(c)[1]}; low {h.window(h.loss(c)[0])[0]:.3f} bar; "
              f"bed on source 2 {h.outlet(h.SET_2, h.loss(c)[0]):.2f}" for c in ("first", "design", "outbreak")]
    lines.append(f"largest loss {most:.2f} bar; growth allowed {kmax:.2f}; "
                 f"years at 2 % {math.log(kmax)/math.log(1.02):.1f}")
    have = h.tank_available()
    fall = have - (h.tank() - h.SET_1)
    lines.append(f"tank needed {h.tank():.2f}, lower bound {have:.2f}, missing {h.tank()-have:.2f} bar abs; "
                 f"set {fall:.2f}; bed {h.outlet(fall, grown):.2f} bar gauge")
    lines.append(f"line from the sources {h.SUPPLY_EXTRA*h.flows('design')[0]:.0f} L/min, "
                 f"bore {1000*h.tube(h.SUPPLY_EXTRA*h.flows('design')[0])[0]:.1f} mm; ICU branch {h.branch_sizes()['intensive care']} mm")
    return lines


def curves():
    rows = []
    for q in range(50, 1501, 25):
        r = [q]
        for s in (22, 28, 35, 42):
            r.append(bar(p.drop(5.1009e5, 1, p.BORE[s], q, 1)) * 1e5)
        rows.append([float(x) for x in r])
    table("gradient", ["q", "d22", "d28", "d35", "d42"], rows)
    table("purge", ["n", "mixed", "plug"],
          [[k / 20, .93 * (1 - math.exp(-k / 20)), .93 if k >= 20 else 0.0] for k in range(0, 121)])
    from design import hospital as h
    table("growth", ["year", "loss"], [[float(y), h.loss("first")[0] * 1.02**(1.8 * y)] for y in range(31)])


def examples():
    """Worked examples, self-tests and exercises."""
    P1 = 4.2e5 + p.PATM
    out = ["example 1: 36 beds, a = 0.25, 8 L/min; branch 70 m, 22 mm"]
    n, a, v = 36, .25, 8
    mean, s = n * a * v, v * math.sqrt(n * a * (1 - a))
    q = mean + p.KAPPA * s
    g, re = p.flux(q, .0202)
    f = p.friction(re, p.ROUGH / .0202)
    out.append(f"  mean {mean:.1f}, s {s:.3f}, level {q:.2f}; G {g:.3f}, Re {re:.0f}, f {f:.5f}")
    Pb = 4.1e5 + p.PATM
    out.append(f"  rho {Pb*p.M/(p.R*p.TB):.3f}; drop {p.drop(Pb,70,.0202,q):.1f} Pa; 15 mm: {p.drop(Pb,70,.0136,q):.0f} Pa")
    out.append("example 2: ring 60, 80, 100 m of 28 mm; loads 200 and 300")
    sec = [(60, .0262), (80, .0262), (100, .0262)]
    q = p.ring(sec, [200., 300.])
    out.append("  flows " + " ".join(f"{x:.2f}" for x in q) + "; p " + " ".join(
        f"{bar(x):.4f}" for x in p.ring_pressures(4.15e5, sec, q)))
    x = q[0]
    out.append("  with n = 2: check sum of L q|q|: " + ", ".join(
        f"{t}: {60*t*abs(t)+80*(t-200)*abs(t-200)+100*(t-500)*abs(t-500):.0f}" for t in (250, 260, 270, 280, 290, 300)))
    for cut in (0, 1, 2):
        qq = p.ring(sec, [200., 300.], cut)
        out.append(f"  cut {cut}: " + " ".join(f"{bar(x):.4f}" for x in p.ring_pressures(4.15e5, sec, qq, cut)))
    vol = p.volume([(180, 22), (60, 15)])
    pa, pz = 1000e3 + 90.0e3, 993.8e3 + 90.3e3
    out.append(f"example 3: V {vol*1000:.2f} L; leak {p.leak(vol, pa, 294.15, pz, 292.85, 24*3600):.4f} L/h; "
               f"expected tight {(pa*292.85/294.15-90.3e3)/1000:.2f} kPa gauge")
    out.append(f"  corrected loss {(pa - pz*294.15/292.85)/1000:.2f} kPa in 24 h; 0.2 K of doubt = {.2*pa/294.15/1000:.2f} kPa")
    out.append("exercises")
    out.append(f" 2: 32 beds a .2 v 6: mean {32*.2*6:.1f} s {6*math.sqrt(32*.16):.2f} level {32*.2*6+p.KAPPA*6*math.sqrt(32*.16):.1f}")
    out.append(f" 3: 28 to 35: {(26.2/32.6)**5:.3f}; to 22: {(26.2/20.2)**5:.2f}")
    d = p.bore_needed(P1, 40, 300)
    out.append(f" 4: 300 L/min 40 Pa/m: {d*1000:.2f} mm; 22 mm gives {p.drop(P1,1,.0202,300):.1f}, 28 gives {p.drop(P1,1,.0262,300):.1f} Pa/m")
    out.append(f" 5: sides 90 and 160 m: share {1/(1+math.sqrt(90/160)):.3f}; of 420: {420/(1+math.sqrt(90/160)):.0f}")
    out.append(f" 6: loss .12: N=2 {bar(p.lowest_first_set(2,.12e5,.1e5,.05e5,.1e5)):.2f}; N=3 {bar(p.lowest_first_set(3,.12e5,.1e5,.05e5,.1e5)):.2f}")
    out.append(f" 7: 80 L zone 200 L/min 4.0 to 3.7: {p.fall_time(.08,4e5,3.7e5,200):.1f} s")
    out.append(f" 8: 300 L, 450+90 kPa, +1.5 K at 291: {540*1.5/291.15:.2f} kPa; leak hidden {p.leak(.3,540e3,291.15,540e3,292.65,7200):.2f} L/h")
    out.append(f" 9: purge N2 to 0.92 of 0.93: {p.sweeps(0,.93,.92):.2f}; cycles 5.0/1.2: {math.log(.93/.01)/math.log(5/1.2):.2f}")
    return out


def bed_from(p_in):
    """Bed pressures (Pa gauge) of the chosen ring for the pressure p_in at the interface
    point: ring whole, then each of the four sections closed."""
    loads = [p.level(p.FAMILY)[1], p.level(p.WARDS)[1], 700.0]
    j1, out = p.along(CHOICE, Q, p_in)[0], []
    for cut in (None, 0, 1, 2, 3):
        x = p.ring_pressures(j1, RING, p.ring(RING, loads, cut), cut)[2]
        out.append(math.sqrt((x + p.PATM)**2 - p.squares(25, .0262, 600)
                             - p.squares(5, .0136, 60)) - p.PATM)
    return out


def review():
    """Numbers added after the reviews: inputs of the wards, 4.2 bar as a set pressure,
    hand estimates with the exponent 1.8, the visible leak, the visible limits."""
    out = ["ward, beds, a, flow, mean, variance"]
    for a in p.demand.AREAS:
        w = p.demand.probability(a, True)
        out.append(f"  {a.name:15s} {a.beds:3d} {w:.4f} {a.flow:3d} "
                   f"{a.beds*w*a.flow:6.2f} {a.beds*w*(1-w)*a.flow**2:6.2f}")
    more = Q["M1"] + 4                     # recovery by the guide: 10 + 6 (n - 1) = 28
    out.append(f"recovery 28 instead of 24: main {more:.1f} L/min, {p.demand.nm3h(more):.1f} Nm3/h, "
               f"bore with 25 % {1000*p.bore_needed(p.P_SET+p.PATM, p.LOSS/295, 1.25*more):.2f} mm")
    for start, text in ((4.2e5, "4.20 at the interface"), (4.05e5, "set 4.20"), (3.83e5, "set 3.98")):
        b = [bar(x) for x in bed_from(start)]
        out.append(f"{text}: bed, ring whole {b[0]:.3f}, worst cut {min(b):.3f}, "
                   f"losses {bar(start)-b[0]:.3f} and {bar(start)-min(b):.3f}")
    worst = p.P_SET - min(bed_from(p.P_SET))
    out.append(f"set 2 for the bed {3.7+bar(worst)+.15:.3f}, for 3.80 in the network {3.8+.15:.2f}; "
               f"losses x 1.15: {1.15*bar(worst):.4f}, set 2 {3.7+1.15*bar(worst)+.15:.3f}")
    out.append(f"valve that opens at no difference: gap {4.05-4.00:.2f} at 4.00 and {4.05-3.98:.2f} at 3.98")
    for size in (35, 42):
        g = p.drop(p.P_SET + p.PATM, 1, p.BORE[size], 1.25 * Q["M1"], 1)
        out.append(f"main at {1.25*Q['M1']:.0f} L/min in {size} mm: {g:.1f} Pa per m of equivalent length")
    f, re = .02, 4 * p.RHO_B * .01628 / (math.pi * .0202 * p.MU)
    steps = []
    for _ in range(3):
        f = (-2 * math.log10(p.ROUGH / .0202 / 3.7 + 2.51 / (re * math.sqrt(f))))**-2
        steps.append(f"{f:.5f}")
    out.append(f"Colebrook from 0.02 at Re {re:.4g}: " + ", ".join(steps))
    out.append("local exponent of f in Re: " + ", ".join(
        f"{r:.0f}: {math.log(p.friction(1.1*r, 5e-5)/p.friction(r, 5e-5))/math.log(1.1):.3f}"
        for r in (30000, 45000, 68000)))
    end = bar(p.along(OFFER, Q)[-1])
    k = ((5.1009**2 - 4.6009**2) / (5.1009**2 - (end + .9009)**2))**(1 / 1.8)
    out.append(f"by hand, exponent 1.8: offer {k:.3f}; reserve {(.2/.08)**(1/1.8):.2f}; "
               f"split {700/(1+(150/110)**(1/1.8)):.0f}; quarter {.5**1.8:.3f}")
    fx = [45*x*abs(x) + 45*(x-35)*abs(x-35) + 60*(x-150)*abs(x-150) + 110*(x-850)*abs(x-850)
          for x in (425, 430)]
    out.append(f"ring by hand: F(425) {fx[0]/1e6:.2f}e6, F(430) {fx[1]/1e6:.2f}e6, "
               f"root {425 - 5*fx[0]/(fx[1]-fx[0]):.0f}")
    t = 1090 * .5 / 293
    out.append(f"visible leak, 378 L, 2 h, u(T) 0.5 K: {2*math.sqrt(2)*378/(101.3*2)*math.hypot(.05, t):.1f} L/h; "
               f"example 3: {2*math.sqrt(2)*.2*1090/294.15:.1f} kPa")
    out.append(f"molar mass over air {p.M*1000/28.965:.2f}: 0.040 bar -> {.04*p.M*1000/28.965:.3f} bar")
    held = read("design", "oxygen_tank_gas")
    out.append(f"tank {held} Nm3 at {p.demand.nm3h(Q['M1']):.1f} Nm3/h: {held/p.demand.nm3h(Q['M1'])*60:.1f} min; "
               f"pipes from 4.05: {p.fall_time(.3783, 4.05e5, 3.7e5, Q['M1']):.1f} s")
    years = math.log((.13 / .072)**(1 / 1.8)) / math.log(1.02)
    out.append(f"set 2 at 3.98: largest loss {3.98-.15-3.7:.2f} bar, {years:.1f} years")
    out.append(f"ICU branch 35 instead of 28: saves {.0134*(1-(26.2/32.6)**4.8):.4f} bar; "
               f"outbreak main {1.219*Q['M1']:.0f} + {30*10/.95:.0f} - {1.219*94-50:.0f} = "
               f"{1.219*Q['M1'] + 30*10/.95 - (1.219*94-50):.0f}")
    five = p.drop(4.1e5 + p.PATM, 70, .0136, 300)
    out.append(f"example 1, five beds with 60: 15 mm loses {five/1000:.1f} kPa; "
               f"with the exponent 1.8 {5.1*(300/120.35)**1.8:.1f} kPa")
    vt, start, need, gas, event, count, each, use = (read("design", k) for k in (
        "oxygen_tank_volume", "oxygen_tank_start", "oxygen_tank_pressure_needed", "oxygen_tank_gas",
        "plant_event_tank_gas", "manifold_cylinder_count", "manifold_cylinder_gas", "demand_design_average"))
    out.append(f"tank by hand, 315 K: gas {vt*(start-need)/1.01325*273.15/315:.2f} Nm3 (design {gas}); "
               f"after the event {start-1.01325*event/vt*315/273.15:.2f} bar; "
               f"cylinders {count*each/use:.1f} h")
    out.append(f"ex 6: largest loss for three sources and 4.3 bar {4.3-3.7-.15-.4:.2f}; "
               f"with 3.80 in the network {3.8+.15+.4:.2f} bar")
    out.append(f"example 2, the two ways to b: {60*276**2+80*76**2:.3e} and {100*224**2:.3e}")
    return out


def main() -> None:
    write_output(__file__, "a_flows", flows())
    write_output(__file__, "b_sizes", fold(sizing()))
    write_output(__file__, "c_published", published())
    ring_lines, bed = loops()
    write_output(__file__, "d_ring", fold(ring_lines))
    write_output(__file__, "e_sources", sources(bed))
    t, vol, _ = times()
    write_output(__file__, "f_times", fold(t))
    write_output(__file__, "h_tests", fold(tests(vol)))
    write_output(__file__, "m_examples", fold(examples()))
    write_output(__file__, "x_checks", fold(checks()))
    write_output(__file__, "p_project", fold(project()))
    write_output(__file__, "r_review", fold(review()))
    curves()
    rec = {"unit": "bar", "tag": "computed", "source": "companion/ch30/ch30_numbers.py",
           "retrieved": "2026-12-25"}
    publish("ch30", {
        "example_network_bed_pressure": {"value": round(bed[0], 3), **rec,
            "note": "gauge pressure at the last intensive care outlet, example network with ring"},
        "example_network_design_flow": {**rec, "value": round(Q["M1"], 1), "unit": "L/min",
            "note": "design flow of the main (20 C, 101.325 kPa), before the 25 % of the supply line"},
        "example_network_volume": {**rec, "value": round(vol * 1000, 1), "unit": "L",
            "note": "inside volume of the main pipes of the example network"}})


def fold(lines, width=76):
    out = []
    for s in lines:
        while len(s) > width:
            k = s.rfind(" ", 0, width)
            out.append(s[:k])
            s = "    " + s[k + 1:]
        out.append(s)
    return out


if __name__ == "__main__":
    main()
