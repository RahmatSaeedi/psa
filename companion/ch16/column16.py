"""Chapter 16: the test column of chapter 12 in the book's simulator (companion/psa/).

    python companion/ch16/column16.py      # some minutes; tables, plot data, handover

Nothing of the simulator is changed here. The runs differ only in what is put in.
"""
from __future__ import annotations

import csv
import dataclasses
import os
import sys
import textwrap
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
from bookdata import ROOT, constant, publish, read, write_output     # noqa: E402
import psa.column as psa_column                                      # noqa: E402
from psa import Bed, Column, Port, Sorbent, breakthrough             # noqa: E402
from psa import physics as ph                                        # noqa: E402
from psa.parameters import AIR, R                                    # noqa: E402

ATM = 101325.0
T0 = 296.15                                   # K, 23 C, as in chapters 9 and 12
U = constant("sample_column_velocity")        # m/s, superficial, at the inlet
P = constant("cycle_n2_pressure_high") / constant("air_nitrogen") * ATM
FLOW = U * P / (R * T0)                       # mol/(m2 s)
LIMIT = constant("sample_column_limit")       # mole fraction of N2 at the outlet
NO_HEAT = 1e9                                 # J/(kg K): T cannot change

REAL = Sorbent()
BED = Bed(length=constant("sample_column_length"))
# the assumptions of chapter 12: one k, no pores, no mixing, no heat, no pressure drop
S12 = Sorbent(cp=NO_HEAT, fixed_k=(constant("test_column_ldf_rate"),) * 3, eps_p=0.0,
              pellet_density=constant("lilsx_bed_density") / (1 - BED.eps_b))
B12 = dataclasses.replace(BED, peclet=1e9, ergun=1e-3)
COLD = dataclasses.replace(REAL, cp=NO_HEAT)

# each row adds one effect to the row above
LADDER = [("ch12", S12, B12),
          ("pores", dataclasses.replace(S12, eps_p=REAL.eps_p, pellet_density=REAL.pellet_density), B12),
          ("k", COLD, B12),
          ("mixing", COLD, dataclasses.replace(BED, ergun=1e-3)),
          ("friction", COLD, BED),
          ("heat", REAL, BED)]
# the same with heat from the first row on: chapter 12 gave 24.0 s with heat but without pores and with one k
HOT = [("ch12+heat", dataclasses.replace(S12, cp=REAL.cp), B12),
       ("pores", dataclasses.replace(REAL, fixed_k=S12.fixed_k), B12),
       ("k", REAL, B12),
       ("mixing, friction", REAL, BED)]


def run(s=REAL, b=BED, cells=60, t_end=36.0, limited=True, flow=FLOW, save=()):
    return breakthrough(s, b, flow, P=P, T=T0, t_end=t_end, cells=cells, limited=limited, save=save)


def time_of(o, y=LIMIT):
    """First time at which the outlet has N2 mole fraction y."""
    i = int(np.argmax(o.y_out[0] >= y))
    return float(np.interp(y, o.y_out[0][i - 1:i + 1], o.t[i - 1:i + 1]))


def y_at(o, t):
    return float(np.interp(t, o.t, o.y_out[0]))


def regenerated(purge, s=REAL, b=BED, cells=240, t_end=28.0, t_purge=20.0, t_fill=20.0):
    """The bed after regeneration. Start: equilibrium with 0.8 atm N2 + 0.2 atm O2 at 23 C (chapters 9
    and 12). Then `purge` mol/m2 of O2 from the product end at 1 atm, then O2 from the same end up to the
    pressure of the feed, then air at the feed end. Time 0 is the start of the feed."""
    c = Column(s, b, cells)
    c.fill(ATM, (constant("cycle_n2_pressure_low"), 1 - constant("cycle_n2_pressure_low"), 0.0), T0)
    o2, last = np.array([0.0, 1.0, 0.0]), cells - 1

    def part(ports, t_end, dt_max, note=lambda t: None):
        t, dt = 0.0, 1e-3
        while t < t_end - 1e-9:
            done, dt = c.step(min(dt, dt_max, t_end - t), ports)
            t += done
            note(t)

    if purge:
        j = purge / t_purge
        part([Port(last, y=o2, T=T0, flow=j), Port(0, P=ATM, y=o2, T=T0, C=50 * j / ATM)], t_purge, 0.05)
    top = Port(last, P=P, y=o2, T=T0, C=5e-5, way=1)
    part([top], t_fill, 0.05)
    c1 = float(c.c[0].mean())
    q1, cold, warm, first = c.q[0].mean(), c.T.min() - T0, c.T.max() - T0, c.y[0, -1]
    ts, ys, made = [0.0], [first], [0.0]
    out, plateau = Port(last, P=P, y=o2, T=T0, C=50 * FLOW / P), []

    def note(t):
        ts.append(t), ys.append(c.y[0, -1]), made.append(-out.moles[1])
        if t >= 10 and not plateau:           # one fifth of the way in: behind the front, past the cooled inlet
            plateau.extend((float(c.T[cells // 5] - T0), float(c.q[0, cells // 5])))

    part([Port(0, y=AIR, T=T0, flow=FLOW), out], t_end, 0.1, note)
    ts, ys = np.array(ts), np.array(ys)
    return {"t": ts, "y": ys, "t1": float(ts[np.argmax(ys >= LIMIT)]), "t10": float(ts[np.argmax(ys >= 0.1)]),
            "t50": float(ts[np.argmax(ys >= 0.5 * AIR[0])]), "q1": float(q1), "c1": c1, "plateau": plateau, "cold": cold, "warm": warm,
            "first": float(first), "peak": float(ys[ts < 2].max()), "fill": float(top.moles[1]),
            "made": made[int(np.argmax(ys >= LIMIT))]}


PURGES = (0, 100, 200, 400)                   # mol O2 per m2


def hand_regenerated():
    """Capacity between the start and the feed, isothermal (chapter 12): stoichiometric time.
    Second value: with the gas in the pores counted as well."""
    p1 = constant("cycle_n2_pressure_low")
    pf, pr = AIR * P, np.array([p1, 1 - p1, 0.0]) * ATM
    dq = float((ph.equilibrium(REAL, pf[:, None], T0) - ph.equilibrium(REAL, pr[:, None], T0))[0, 0])
    rho, c = (1 - BED.eps_b) * REAL.pellet_density, AIR[0] * P / (R * T0)
    eps = BED.eps_b + (1 - BED.eps_b) * REAL.eps_p
    return dq, *(BED.length * (e * c + rho * dq) / (FLOW * AIR[0]) for e in (BED.eps_b, eps))


def loading(p, T):
    """Equilibrium loadings (mol/kg) of N2 and of O2 with Ar at partial pressures p (Pa) and T (K)."""
    q = ph.equilibrium(REAL, np.asarray(p)[:, None], T)[:, 0]
    return float(q[0]), float(q[1] + q[2])


def hot_state(p_start):
    """Behind the front: c_s dT = Q_N (q_N2 - q_N1) - Q_O (q_O1 - q_O2), loadings at the hot temperature,
    solved by repetition. Start: 23 C and partial pressures p_start. No flow program is used."""
    n1, o1 = loading(p_start, T0)
    rise = 0.0
    for _ in range(200):
        n2, o2 = loading(AIR * P, T0 + rise)
        rise = 0.5 * rise + 0.5 * (REAL.heat[0] * (n2 - n1) - REAL.heat[1] * (o1 - o2)) / REAL.cp
    return dict(rise=rise, n1=n1, o1=o1, n2=n2, o2=o2, c=AIR[0] * P / (R * (T0 + rise)))


def closures(p=P, u=U, cn=0.0):
    """The transport numbers of one place, 23 C, without the simulator: D_m, D_K, D_p (no tortuosity), Re, Sc,
    k_f, the two terms of 1/k (s), and the step at which explicit uptake empties the gas: eps_t [..]/(1 - eps_b)."""
    ct, r = p / (R * T0), REAL.d_p / 2
    rho = 0.0280134 * cn + 0.0319988 * (ct - cn)
    mu = ph.MU * (T0 / 298.15) ** 0.7
    Dm = ph.DIFF * (T0 / 298.15) ** 1.75 * ATM / p
    DK = 2 / 3 * REAL.pore_radius * np.sqrt(8 * R * T0 / (np.pi * 0.02896))
    Dp = 1 / (1 / Dm + 1 / DK)
    Re, Sc = rho * u * REAL.d_p / mu, mu / (rho * Dm)
    kf = (2 + 1.1 * Sc ** (1 / 3) * Re ** 0.6) * Dm / REAL.d_p
    pore, film = REAL.tortuosity * r * r / (15 * REAL.eps_p * Dp), r / (3 * kf)
    eps = BED.eps_b + (1 - BED.eps_b) * REAL.eps_p
    return dict(mu=mu, Dm=Dm, DK=DK, Dp=Dp, Re=Re, Sc=Sc, kf=kf, pore=pore, film=film,
                limit=eps * (pore + film) / (1 - BED.eps_b))


def van_leer(x, first):
    """In place of the function `slopes` of column.py, for one comparison: harmonic mean of the two changes."""
    d = x[..., 1:] - x[..., :-1]
    a, b = d[..., :-1], d[..., 1:]
    out = np.zeros_like(x)
    same = a * b > 0
    out[..., 1:-1][same] = (a * b)[same] / (a + b)[same]
    for j in first:
        out[..., j] = 0
    return out


def local_rate(cn, co):
    """k of N2 (1/s) and q*/c (m3/kg) at concentrations cn, co (mol/m3), 23 C, inlet velocity."""
    b = ph.affinity(REAL, T0)[:, 0]
    a = REAL.qmax * b[0] * R * T0 / (1 + (b[0] * cn + b[1] * co) * R * T0)
    rho = 0.0280134 * cn + 0.0319988 * co
    return float(ph.transfer(REAL, BED.eps_b, U, P, T0, rho) / (REAL.pellet_density * a)), float(a)


CHANGES = [("tortuosity 6 instead of 3", dict(s=dataclasses.replace(REAL, tortuosity=6.0))),
           ("pore radius 65 nm instead of 150", dict(s=dataclasses.replace(REAL, pore_radius=6.5e-8))),
           ("pellet 2.0 mm instead of 1.6", dict(s=dataclasses.replace(REAL, d_p=2e-3))),
           ("q_max 10 % lower", dict(s=dataclasses.replace(REAL, qmax=0.9 * REAL.qmax))),
           ("feed flow 5 % higher", dict(flow=1.05 * FLOW)),
           ("tortuosity 6 and flow 5 % higher", dict(s=dataclasses.replace(REAL, tortuosity=6.0), flow=1.05 * FLOW)),
           ("tortuosity 6 and q_max 10 % lower", dict(s=dataclasses.replace(REAL, tortuosity=6.0, qmax=0.9 * REAL.qmax))),
           ("tortuosity 6 and pellet 2.0 mm", dict(s=dataclasses.replace(REAL, tortuosity=6.0, d_p=2e-3))),
           ("tortuosity 6 q_max -10 % flow +5 %", dict(s=dataclasses.replace(REAL, tortuosity=6.0, qmax=0.9 * REAL.qmax), flow=1.05 * FLOW)),
           ("wall 20 W/(m2 K), D 0.1 m", dict(b=dataclasses.replace(BED, wall_h=20.0, wall_T=T0, diameter=0.1)))]


def job(a):
    name, kw = a
    psa_column.AIM = kw.pop("aim", 0.5)       # share of the gas that may leave a cell in one step
    keep = psa_column.slopes
    if kw.pop("van_leer", False):
        psa_column.slopes = van_leer
    o = run(**kw)
    psa_column.AIM, psa_column.slopes = 0.5, keep
    held = o.column.moles() - o.moles_start
    return name, {"t1": time_of(o), "t10": time_of(o, 0.1), "t50": time_of(o, 0.5 * AIR[0]), "y26": y_at(o, 26.0),
                  "y20": y_at(o, 20.0), "y19": y_at(o, 19.0),
                  "rise": float(o.column.T.max() - T0), "drop": float(o.column.P[0] - P), "steps": len(o.t),
                  "closure": float(np.abs(o.moles_in - o.moles_out - held).max() / o.moles_in.sum()),
                  "t": o.t, "y": o.y_out[0], "T_out": o.T_out,
                  "profiles": [(p[0], p[1], p[2][0], p[4]) for p in o.profiles], "q": o.column.q[0]}


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(s, 78, subsequent_indent="    ",
                                                                          drop_whitespace=False)])


def table(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", f"ch16-{name}.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.5g}" for x in r] for r in rows])


GRIDS = (15, 30, 60, 120, 240)


def main():
    jobs = [("L" + n, dict(s=s, b=b, cells=120)) for n, s, b in LADDER]
    jobs += [("M" + n, dict(s=s, b=b, cells=240)) for n, s, b in LADDER[2:5]]
    jobs += [("H" + n, dict(s=s, b=b, cells=120, t_end=34.0)) for n, s, b in HOT]
    jobs += [(f"V{n}", dict(cells=n, van_leer=True, t_end=30.0)) for n in GRIDS[1:]]
    jobs += [(f"{'S' if lim else 'U'}{n}", dict(cells=n, limited=lim, t_end=30.0)) for n in GRIDS for lim in (True, False)]
    jobs += [("C" + n, dict(cells=120, t_end=34.0, **kw)) for n, kw in CHANGES]
    jobs += [("profiles", dict(cells=120, t_end=27.0, save=(5.0, 10.0, 15.0, 20.0)))]
    jobs += [("short", dict(cells=120, t_end=30.0, aim=0.1))]
    with ProcessPoolExecutor(6) as pool:
        r = dict(pool.map(job, sorted(jobs, key=lambda j: -j[1]["cells"])))
        reg = list(pool.map(regenerated, PURGES))

    L = [f"feed {FLOW:.2f} mol/(m2 s), {P / 1e5:.3f} bar = {P / ATM:.3f} atm, {T0} K", "", "one effect more in each row, 120 cells",
         f"{'':10s}{'t(1 %)':>8}{'t(10 %)':>9}{'t(half)':>9}{'y at 26 s':>11}{'rise K':>8}{'drop Pa':>9}"]
    for n, _, _ in LADDER:
        x = r["L" + n]
        L.append(f"{n:10s}{x['t1']:8.2f}{x['t10']:9.2f}{x['t50']:9.2f}{x['y26']:11.4f}{x['rise']:8.1f}{x['drop']:9.0f}")
    L += ["", f"chapter 12, formula: {read('ch12', 'column_breakthrough_time'):.2f} s",
          f"largest closure error of the six runs: {max(r['L' + n]['closure'] for n, _, _ in LADDER):.1e}",
          f"with heat, y at 20 s: {r['Lheat']['y20']:.1e}"]
    L += ["the same three rows with 240 cells: " + ", ".join(f"{n} {r['M' + n]['t1']:.2f}" for n, _, _ in LADDER[2:5]) + " s"]
    L += ["", "with heat from the first row on, 120 cells"]
    for n, _, _ in HOT:
        x = r["H" + n]
        L.append(f"{n:18s}t(1 %) {x['t1']:6.2f}, t(half) {x['t50']:6.2f}, y at 26 s {x['y26']:.3f}")
    h, eps, rho = hot_state([0.0, P, 0.0]), BED.eps_b + (1 - BED.eps_b) * REAL.eps_p, (1 - BED.eps_b) * REAL.pellet_density
    qc, cc = loading(AIR * P, T0)[0], AIR[0] * P / (R * T0)
    fed = FLOW * AIR[0] / BED.length
    L += [f"by hand, clean bed: q_O {h['o1']:.3f} -> {h['o2']:.3f}, q_N {h['n2']:.3f} mol/kg, rise {h['rise']:.1f} K, c_N hot {h['c']:.1f} mol/m3",
          f"by hand, heat: q_N cold {qc:.3f}, c_N cold {cc:.1f}; shorter by {(eps * (cc - h['c']) + rho * (qc - h['n2'])) / fed:.1f} s;"
          f" t_st cold {(eps * cc + rho * qc) / fed:.1f}, hot {(eps * h['c'] + rho * h['n2']) / fed:.1f} s", ""]
    for name, x in (("clean bed, feed pressure", closures()), ("1 atm, 10 mol/(m2 s) of O2", closures(ATM, 10 * R * T0 / ATM))):
        L.append(f"{name}: D_m {x['Dm']:.3e}, D_K {x['DK']:.3e}, D_p {x['Dp']:.3e} m2/s, Re {x['Re']:.0f}, Sc {x['Sc']:.3f}, k_f {x['kf']:.4f} m/s, "
                 f"pore {x['pore']:.4f} + film {x['film']:.4f} s, explicit limit {x['limit']:.3f} s")
    L.append(f"heat conduction: 0.3 + {0.5 * REAL.d_p * FLOW * (np.array(REAL.heat) * 0 + AIR) @ np.array(psa_column.CP):.2f} W/(m K)")
    c = np.array([[0.0, P / (R * T0)], [AIR[0] * P / (R * T0), (1 - AIR[0]) * P / (R * T0)]])
    for name, x in zip(("clean bed ahead of the front", "bed in equilibrium with feed"), c):
        k, slope = local_rate(*x)
        L.append(f"{name}: q*/c of N2 {slope:.5f} m3/kg, k {k:.3f} 1/s")
    save("ladder", L)

    G = [f"all effects; t(1 %) in s, y at 26 s", f"{'cells':>6}{'limited':>9}{'y26':>8}{'upwind':>9}{'y26':>8}{'steps':>7}"]
    for n in GRIDS:
        a, b = r[f"S{n}"], r[f"U{n}"]
        G.append(f"{n:6d}{a['t1']:9.2f}{a['y26']:8.4f}{b['t1']:9.2f}{b['y26']:8.4f}{a['steps']:7d}")
    d = [r[f"U{2 * n}"]["t1"] - r[f"U{n}"]["t1"] for n in GRIDS[:-1]]
    G += ["upwind, ratio of successive differences: " + " ".join(f"{a / b:.2f}" for a, b in zip(d, d[1:])),
          f"upwind, extrapolated 2 t240 - t120: {2 * r['U240']['t1'] - r['U120']['t1']:.2f} s"]
    G.append("van Leer slope instead of superbee: " + ", ".join(f"{n} cells {r[f'V{n}']['t1']:.2f}" for n in GRIDS[1:]) + " s")
    G.append(f"120 cells, time step one fifth: {r['short']['t1']:.2f} s")
    save("grid", G)

    C = ["one input changed, 120 cells, all effects", f"{'':36s}{'t(1 %)':>8}{'rise K':>8}",
         f"{'base case':36s}{r['Lheat']['t1']:8.2f}{r['Lheat']['rise']:8.1f}"]
    C += [f"{n:36s}{r['C' + n]['t1']:8.2f}{r['C' + n]['rise']:8.1f}" for n, _ in CHANGES]
    C.append(f"tortuosity, q_max and flow together: N2 at 19 s {r['Ctortuosity 6 q_max -10 % flow +5 %']['y19']:.3f}")
    save("changes", C)

    # hand estimate with the N2 at the start of the feed and the hot loading from the balance of heat
    p1 = constant("cycle_n2_pressure_low")
    h = hot_state(np.array([p1, 1 - p1, 0.0]) * ATM)
    est = [(eps * (h["c"] - x["c1"]) + rho * (h["n2"] - x["q1"])) / fed for x in reg]
    dq, t_hand, t_pores = hand_regenerated()
    save("regenerated", ["start 0.8 atm N2 + 0.2 atm O2; purge with O2; filled with O2; then fed. 240 cells",
         f"{'purge':>6}{'filling':>9}{'q_N':>7}{'c_N':>6}{'y start':>9}{'t(1 %)':>8}{'t(10 %)':>9}{'t(half)':>9}{'made':>6}{'T min':>7}{'T max':>7}"]
         + [f"{p:6d}{x['fill']:9.0f}{x['q1']:7.3f}{x['c1']:6.1f}{x['first']:9.4f}{x['t1']:8.2f}{x['t10']:9.2f}{x['t50']:9.2f}"
            f"{x['made']:6.0f}{x['cold']:7.1f}{x['warm']:7.1f}" for p, x in zip(PURGES, reg)]
         + ["by hand from q_N and c_N, hot bed: " + " ".join(f"{x:.1f}" for x in est) + " s",
            f"by hand, state behind the front: q_N {h['n1']:.3f} -> {h['n2']:.3f}, q_O {h['o1']:.3f} -> {h['o2']:.3f} mol/kg, rise {h['rise']:.1f} K, c_N {h['c']:.1f} mol/m3",
            "simulator there: rise " + " ".join(f"{x['plateau'][0]:.1f}" for x in reg) + " K, q_N " + " ".join(f"{x['plateau'][1]:.3f}" for x in reg),
            "purge, filling and O2 made until t(1 %) in mol/m2, q_N in mol/kg and temperatures (K from 23 C) when the feed starts",
            "largest N2 fraction at the outlet in the first 2 s: " + " ".join(f"{x['peak']:.4f}" for x in reg),
            f"by hand, no heat, no zone: dq {dq:.3f} mol/kg, t_st {t_hand:.2f} s, with gas in pores {t_pores:.2f} s"])

    ts = np.arange(18, 34.01, 0.1)
    cold, hot = r["Lfriction"], r["Lheat"]
    table("curves", ["t", "ch12", "cold", "hot"], [(t, np.interp(t, r["Lch12"]["t"], r["Lch12"]["y"]),
          np.interp(t, cold["t"], cold["y"]), np.interp(t, hot["t"], hot["y"])) for t in ts])
    table("regenerated", ["t"] + [f"p{p}" for p in PURGES],
          [[t] + [np.interp(t, x["t"], x["y"]) for x in reg] for t in np.arange(0, 28.01, 0.1)])
    table("grid", ["n", "lim", "up"], [(n, r[f"S{n}"]["t1"], r[f"U{n}"]["t1"]) for n in GRIDS])
    pr = r["profiles"]["profiles"]
    table("profiles", ["z"] + [f"{k}{int(p[0] + .5)}" for p in pr for k in ("y", "T")],
          [[z] + [v for p in pr for v in (p[2][i], p[3][i] - 273.15)] for i, z in enumerate(pr[0][1])])
    rec = lambda v, u, n: dict(value=round(v, 3), unit=u, note=n, tag="computed",             # noqa: E731
                               source="companion/ch16/column16.py", retrieved="2026-12-25")
    publish("ch16", {
        "column_breakthrough_hot": rec(r["S240"]["t1"], "s", "test column of chapter 12 with heat, simulator, 240 cells, outlet N2 1 mol per cent"),
        "column_breakthrough_regenerated": rec(reg[2]["t1"], "s", "same column after regeneration to 0.8 atm N2, purge with 200 mol O2/m2 and filling with O2; outlet N2 1 mol per cent"),
        "column_temperature_rise": rec(hot["rise"], "K", "warmest cell of the clean test column, no heat to the wall")})


if __name__ == "__main__":
    main()
