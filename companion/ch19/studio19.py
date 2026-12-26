"""Chapter 19, design studio of Part 3: cycle times, purge and pressure.

    python companion/ch19/studio19.py runs     # simulator, up to an hour
    python companion/ch19/studio19.py          # tables and answers, seconds

`runs` finds, for every setting below, the product flow at which the product
has 92 % O2 (companion/psa, 20 cells) and keeps the results in
expected/studio_runs.json. The rest of the program works only with these
results, rounded as they are printed in the studio, and with the formulas
of the model answer.
"""
from __future__ import annotations

import json
import os
import sys
import textwrap
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import bookdata  # noqa: E402, F401  (one core per process)

RUNS = os.path.join(HERE, "expected", "studio_runs.json")
PURITY = 0.92
CP0 = 2.0e-6                      # purge valve of size 1, mol/(m2 s Pa)
FIXED = dict(purity=PURITY, t_pr=7.0, t_eq=4.0, C_eq=4.5e-5)
START = (20.0, 1.5, 6.0)          # t_ad (s), purge valve, feed (bar)


def key(t, x, P, feed=5.0):
    return f"t{t:g} x{x:g} P{P:g}" + ("" if feed == 5 else f" f{feed:g}")


def one(job):
    """One steady cycle; then one more half cycle that records the load."""
    from ch22.variants22 import TwoStage
    from psa.cycle import simulate
    from psa.parameters import Cycle

    class Loads(TwoStage):
        small = 1.0                              # valve opens at once

    t, x, P, feed = job
    cy = Cycle(t_ad=t, C_purge=x * CP0, P_feed=P * 1e5, C_feed=feed * 1e-5,
               **FIXED)
    r = simulate(cy, halves=900)
    pl = Loads(r.cycle, 20)
    pl.set_state(r.state)
    pl.seen = {}
    pl.half([])
    out = {k: float(getattr(r, k)) for k in (
        "purity", "Ar", "recovery", "product", "feed", "air_ratio",
        "bed_size", "energy", "purge_ratio", "P_high", "P_low", "T_max",
        "u_up")}
    out.update(t=t, x=x, P=P, C_feed=feed, steady=bool(r.steady),
               drift=float(r.T_drift), tank_low=float(r.trace[:, 3].min()),
               start=float(r.trace[0][1]),
               lift={s: {k: float(v[k]) for k in ("ratio", "u", "P")
                         if k in v} for s, v in pl.seen.items()})
    return key(*job), out


def load():
    if not os.path.exists(RUNS):
        return {}
    with open(RUNS, encoding="utf-8") as fh:
        return json.load(fh)


T0, X0, P0 = START
JOBS = ([(t, X0, P0, 5.0) for t in (12.0, 20.0, 28.0, 38.0, 50.0)]
        + [(T0, x, P0, 5.0) for x in (0.5, 1.0, 2.25)]
        + [(T0, X0, P, 5.0) for P in (4.5, 5.0, 5.5, 7.0)])
CHECK = [(t, x, 5.5, 5.0) for t in (20.0, 28.0, 38.0, 50.0)
         for x in (0.5, 1.0, 1.5)]              # all combinations
LAST = [(38.0, 1.0, 5.0, 5.0), (38.0, 1.0, 5.5, 3.6)]    # after the choice
PROOF = [(38.0, 1.0, P, 3.6) for P in (5.3, 5.4)]    # least feed pressure


def calculate(jobs):
    have = load()
    todo = [j for j in jobs if key(*j) not in have]
    with ProcessPoolExecutor(6) as pool:
        for f in as_completed([pool.submit(one, j) for j in todo]):
            name, res = f.result()
            have[name] = res
            print(name, {k: round(v, 3) for k, v in res.items()
                         if k in ("product", "recovery", "bed_size",
                                  "energy", "steady")}, flush=True)
            with open(RUNS, "w", encoding="utf-8", newline="\n") as fh:
                json.dump(have, fh, indent=1)


# ---- the model answer: formulas of the Part, printed data only ----------
R_GAS, T_IN = 8.3145, 298.15
C_REF = 44.615                    # mol/Nm3
Y_O, P_ATM, P_LOSS, ETA = 0.2095, 1.013, 0.5, 0.65     # bar
L_BED, RHO_B, EPS = 1.2, 631.0, 0.39
D_P, MU, M_AIR, G0 = 1.6e-3, 1.84e-5, 0.02896, 9.81
NEED, TANK_NEED, MARGIN, LIMIT = 14.0, 4.6, 0.65, 0.7
F_RANGE = (0.67, 0.95)            # f_exp of the small unit, tbl-ch17-horizontal
MAKER = (1.22 * 0.95, 1.22 * 1.05)    # kWh/Nm3, airsep2020 (chapter 15)
PRICE_Z, PRICE_E, HOURS, YEARS, RATE = 40.0, 0.12, 7000.0, 10, 0.08
DIAMETER = 0.45                   # m, chosen in the answer


def work(p2, p1=P_ATM):
    """Isentropic work of one mole of air, J (eq-ch15-isentropic)."""
    return 3.5 * R_GAS * T_IN * ((p2 / p1)**(1 / 3.5) - 1)


KWH = C_REF / 3.6e6               # J/mol -> kWh/Nm3


def energy(psi, P):
    """kWh per Nm3 of product (eq-ch15-energy-chain, no auxiliaries)."""
    return PURITY / (Y_O * psi) * work(P + P_LOSS) / ETA * KWH


def zeolite(n):
    """kg of both beds per Nm3/h of product; n in mol/(m2 s)."""
    return 2 * L_BED * RHO_B * C_REF / (3600 * n)


def annuity():
    return (1 - (1 + RATE)**-YEARS) / RATE


def worth():
    """Present value, USD, of 1 kWh/Nm3 at 1 Nm3/h during the life."""
    return annuity() * HOURS * PRICE_E


def printed(r):
    """The values as the studio prints them."""
    return dict(t=r["t"], x=r["x"], P=r["P"], psi=round(r["recovery"], 3),
                n=round(r["product"], 2), tank=round(r["tank_low"] / 1e5, 2),
                high=round(r["P_high"] / 1e5, 2),
                low=round(r["P_low"] / 1e5, 2),
                gamma=round(r["purge_ratio"], 2),
                start=round(r["start"] / 1e5, 2))


def cost(p):
    """USD per Nm3/h of calculated product."""
    return PRICE_Z * zeolite(p["n"]) + worth() * energy(p["psi"], p["P"])


def lift_velocity(P):
    """Ergun gradient = weight of the grains; P in bar, 25 C."""
    rho = P * 1e5 * M_AIR / (R_GAS * T_IN)
    a = 150 * MU * (1 - EPS)**2 / (EPS**3 * D_P**2)
    b = 1.75 * rho * (1 - EPS) / (EPS**3 * D_P)
    w = RHO_B * G0
    return (-a + (a * a + 4 * b * w)**0.5) / (2 * b), a, b, rho


def inlet_velocity(C, P_feed, P_bed):
    """Choked feed valve into a bed at P_bed (bar): upper bound."""
    return C * P_feed * R_GAS * T_IN / P_bed


def purge_ratio(p):
    """Purge volume over feed volume, purge valve choked at P_H."""
    n_g = p["x"] * CP0 * p["high"] * 1e5 * p["t"]
    n_f = PURITY / (Y_O * p["psi"]) * p["n"] * (p["t"] + 11)
    return n_g, n_f, (n_g / p["low"]) / (n_f / p["high"])


def product_rule(d, t, x, P):
    """Changes of one input at a time, multiplied (eq-ch17-together)."""
    a = printed(d[key(*START)])
    out = {}
    for q in ("psi", "n"):
        out[q] = a[q]
        for k in (key(t, X0, P0), key(T0, x, P0), key(T0, X0, P)):
            out[q] *= printed(d[k])[q] / a[q]
    return out


def tank_slope(d):
    """Change of the tank pressure per bar of feed, valve 5.0, 38 s, x 1."""
    a, b = (printed(d[key(38, 1.0, P)])["tank"] for P in (5.0, 5.5))
    return (b - a) / 0.5


def least_feed(d):
    """Feed pressure with 4.6 bar in the tank, valve 3.6; the slope of
    the valve 5.0 is assumed (eq-ch19-studio-least)."""
    return 5.5 - (printed(d[key(*LAST[1])])["tank"] - TANK_NEED) / tank_slope(d)


def main():
    from bookdata import write_output
    d = load()
    rows = ["setting            psi   n_P  tank   P_H   P_L Gamma"
            " start      e     m      K"]
    for title, jobs in (("one input at a time", JOBS),
                        ("all combinations at 5.5 bar", CHECK),
                        ("after the choice", LAST),
                        ("least feed pressure, valve 3.6", PROOF)):
        rows.append(title)
        for j in sorted(jobs):
            if key(*j) not in d:
                continue
            p = printed(d[key(*j)])
            rows.append(
                f"{key(*j):16}{p['psi']:6.3f}{p['n']:6.2f}{p['tank']:6.2f}"
                f"{p['high']:6.2f}{p['low']:6.2f}{p['gamma']:6.2f}"
                f"{p['start']:6.2f}{energy(p['psi'], p['P']):7.3f}"
                f"{zeolite(p['n']):6.2f}{cost(p):7.0f}"
                f"{'' if d[key(*j)]['steady'] else ' *'}")
    rows += [f"annuity {annuity():.3f}, 1 kWh/Nm3 is worth {worth():.0f} USD",
             "work J/mol, energy x psi: " + "; ".join(
                 f"{P} {work(P + P_LOSS):.0f} {energy(1, P):.4f}"
                 for P in (4.5, 5.0, 5.5, 6.0, 7.0)),
             f"zeolite x n_P {zeolite(1):.2f}"]
    a, b = (printed(d[key(t, X0, P0)]) for t in (20.0, 28.0))
    f, g = printed(d[key(38, 1.0, 5.5)]), printed(d[key(20, 1.5, 5.5)])
    for name, u, v in (("20 -> 28 s", a, b), ("start -> choice", g, f)):
        dm = zeolite(v["n"]) - zeolite(u["n"])
        de = energy(u["psi"], u["P"]) - energy(v["psi"], v["P"])
        rows.append(f"{name}: dm {dm:.2f} kg, de {de:.4f} kWh, electricity"
                    f" break-even {PRICE_Z * dm / de / annuity() / HOURS:.3f}"
                    " USD/kWh")
    lo, hi = printed(d[key(20, 1.5, 4.5)]), g
    boost = work(TANK_NEED, lo["tank"]) / 0.60 * KWH
    save = (cost(hi) - cost(lo)) / MARGIN - worth() * boost
    top = (cost(hi) - cost(lo)) / F_RANGE[1] - worth() * boost
    rows.append(f"real flow, start: {cost(a) / MARGIN:.0f} USD per Nm3/h;"
                f" booster limit with f_exp {F_RANGE[1]}: {top * NEED:.0f}")
    rows.append(f"booster at 4.5 bar: {work(TANK_NEED, lo['tank']):.0f}"
                f" J/mol, {boost:.4f} kWh/Nm3, {worth() * boost:.0f} USD;"
                f" saves {save:.0f} USD per Nm3/h, {save * NEED:.0f} in all")
    for t, x in ((28.0, 1.5), (28.0, 1.0), (38.0, 1.0)):
        q, r = product_rule(d, t, x, 5.5), printed(d[key(t, x, 5.5)])
        rows.append(f"product rule {t:g} s, x {x:g}: psi {q['psi']:.3f} n"
                    f" {q['n']:.2f}; simulator {r['psi']:.3f} {r['n']:.2f};"
                    f" K {cost(dict(q, P=5.5)):.0f} {cost(r):.0f}")
    for t, x in ((20.0, 1.0), (38.0, 1.5), (38.0, 1.0)):
        q = round(product_rule(d, t, x, 5.5)["psi"], 3)
        r = printed(d[key(t, x, 5.5)])["psi"]
        rows.append(f"rule, pressure and {t:g} s, x {x:g}: psi"
                    f" {q:.3f} against {r:.3f}, error {100 * (q / r - 1):+.1f} %")
    for k in (key(20, 1.5, 5.5), key(38, 1.5, 5.5), key(38, 1.0, 5.5),
              key(50, 0.5, 5.5)):
        n_g, n_f, gam = purge_ratio(printed(d[k]))
        rows.append(f"purge {k}: {n_g:.1f} of {n_f:.0f} mol/m2, Gamma"
                    f" {gam:.3f}")
    u_l, aa, bb, rho = lift_velocity(f["start"])
    u = inlet_velocity(5e-5, 5.5, f["start"])
    rows.append(f"lift at {f['start']} bar: rho {rho:.3f} a {aa:.0f} b"
                f" {bb:.0f} w {RHO_B * G0:.0f} u_l {u_l:.3f}, inlet {u:.3f},"
                f" ratio {u / u_l:.3f}, C at most {5 * LIMIT * u_l / u:.2f}")
    for k in (key(38, 1.0, 5.5), key(*LAST[1])):
        if k in d:
            rows.append(f"recorder {k}: " + ", ".join(
                f"{s} {v['ratio']:.2f} ({v['u']:.3f} m/s, "
                f"{v['P'] / 1e5:.2f} bar)" for s, v in d[k]["lift"].items()))
    if key(*LAST[1]) in d:
        z = printed(d[key(*LAST[1])])
        area = NEED / MARGIN * C_REF / 3600 / z["n"]
        A = 3.14159 / 4 * DIAMETER**2
        sim = z["n"] * A * 3600 / C_REF
        air = PURITY / (Y_O * z["psi"]) * sim
        rows += [f"soft valve: inlet {inlet_velocity(3.6e-5, 5.5, z['start']):.3f}"
                 f" lift {lift_velocity(z['start'])[0]:.3f} ratio "
                 f"{inlet_velocity(3.6e-5, 5.5, z['start']) / lift_velocity(z['start'])[0]:.3f}",
                 f"size: calculated flow {NEED / MARGIN:.2f}, area {area:.4f}"
                 f" m2, D {(4 * area / 3.14159)**0.5:.3f} m",
                 f"D {DIAMETER}: A {A:.4f}, calculated {sim:.1f}, expected"
                 f" {MARGIN * sim:.1f} Nm3/h; zeolite {RHO_B * L_BED * A:.0f}"
                 f" kg a bed; air {air:.0f} Nm3/h, factor {air / sim:.2f}"
                 f" ideal {air / sim / MARGIN:.1f} expected; power"
                 f" {energy(z['psi'], 5.5) * sim:.1f} kW",
                 f"energy {energy(z['psi'], 5.5):.3f}, expected "
                 f"{energy(z['psi'], 5.5) / MARGIN:.2f}; recovery expected "
                 f"{MARGIN * z['psi']:.3f}",
                 "energy of the real product with f_exp: " + ", ".join(
                     f"{f} {energy(z['psi'], 5.5) / f:.2f}"
                     for f in (F_RANGE[0], 0.71, 0.75, F_RANGE[1]))
                 + f"; inside {MAKER[0]:.2f} to {MAKER[1]:.2f} only for"
                 f" {energy(z['psi'], 5.5) / MAKER[1]:.3f} to"
                 f" {energy(z['psi'], 5.5) / MAKER[0]:.3f}",
                 f"tank slope {tank_slope(d):.2f}; least feed pressure with"
                 f" the valve 3.6: {least_feed(d):.2f} bar",
                 f"cost of the choice {cost(z) * NEED / MARGIN:.0f} USD"]
    rows = [line for r in rows for line in textwrap.wrap(
        r, 78, subsequent_indent="    ", replace_whitespace=False,
        drop_whitespace=len(r) > 78)]
    write_output(__file__, "n_studio", rows)
    print("\n".join(rows))
    path = os.path.join(HERE, "..", "..", "diagrams", "data",
                        "ch19-studio.csv")
    with open(path, "w", newline="\n") as fh:
        fh.write("t,small,middle,large\n")
        for t in (20.0, 28.0, 38.0, 50.0):
            fh.write(f"{t:g}," + ",".join(
                f"{cost(printed(d[key(t, x, 5.5)])) / 1000:.4f}"
                for x in (0.5, 1.0, 1.5)) + "\n")


if __name__ == "__main__":
    if "runs" in sys.argv:
        calculate(JOBS + CHECK + LAST + PROOF)
    else:
        main()
