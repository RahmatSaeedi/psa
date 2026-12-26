"""Chapter 18: equalisation, more beds, vacuum, altitude and the choice.

    python companion/ch18/better.py       (seconds)

The cycles come from expected/cycle_runs.csv (written by cycle_runs.py with
the simulator of chapter 17); all other numbers are calculated here.
Pressures are absolute, in bar. A mole of gas per kg of zeolite is "mol/kg".
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, publish, read, write_output   # noqa: E402

R = constant("gas_constant")
T0, TF, BAR = 296.15, 298.15, 1e5
P0 = 1.01325                                      # bar, sea level
QM = constant("lilsx_saturation")
YN, YO = constant("air_nitrogen"), constant("air_oxygen")
YA = constant("air_argon")
CN = 101325 / (R * 273.15)                        # mol per Nm3
KWH = CN / 3.6e6                                  # J/mol -> kWh/Nm3
K = 2 / 7                                         # (gamma - 1)/gamma
ETA = constant("psa_compressor_efficiency")
LOBE = constant("ch18_lobe_factor")
ETA_B = constant("ch18_booster_efficiency")
P_DEL = constant("ch18_delivery_pressure")


def b_of(gas, T=T0):
    """Langmuir constant, 1/bar."""
    return 100 * constant(f"lilsx_{gas}_b0") * math.exp(
        constant(f"lilsx_{gas}_heat") / (R * T))


BN, BO = b_of("n2"), b_of("o2")
EPS_B, EPS_P = constant("psa_bed_porosity"), constant("psa_pellet_porosity")
V_G = (EPS_B + (1 - EPS_B) * EPS_P) / ((1 - EPS_B)
                                       * constant("psa_pellet_density"))
V = V_G * BAR / (R * T0)                          # mol/(kg bar), voids


# ---- lesson a: pressure after equalisation ------------------------------
# [start: equalise]
def content(P, B, v=V, qm=QM):
    """Moles per kg: voids + surface, gas of constant composition."""
    return v * P + qm * B * P / (1 + B * P)


def pressure(n, B, v=V, qm=QM):
    """Pressure at which one kg holds n moles (the quadratic of the text)."""
    c = v + qm * B - n * B
    return 2 * n / (c + math.sqrt(c * c + 4 * v * B * n))
# [end: equalise]


def ladder(PH, PL, m, B):
    """Pressures after 0, 1 ... m equalisations, then the lowest one."""
    a, z = content(PH, B), content(PL, B)
    return [pressure(a - k * (a - z) / (m + 1), B) for k in range(m + 2)]


B_AIR = BN * YN + BO * (YO + YA)


# ---- lesson d: two swings ------------------------------------------------
def tank_share(alpha):
    """Share of the content difference that a tank with alpha times the
    capacity of a bed (straight content) carries from bed to bed."""
    return alpha / (1 + 2 * alpha)


def swing(PH, PL, yl=YN):
    """Constant temperature, feed air at PH, gas with yl nitrogen at PL."""
    def q(P, y):
        s = 1 + BN * P * y + BO * P * (1 - y)
        return QM * BN * P * y / s, QM * BO * P * (1 - y) / s
    (n1, o1), (n2, o2) = q(PH, YN), q(PL, yl)
    dn, do = n1 - n2, o1 - o2
    voids = V * (PH - PL)
    vo = V * (PH * (1 - YN) - PL * (1 - yl))       # light gas in the voids
    vn = V * (PH * YN - PL * yl)
    return dict(dq=dn, do=do, voids=voids, ratio=voids / dn,
                surface=do / (dn + vn) * YN / (1 - YN),
                void=vo / (dn + vn) * YN / (1 - YN))


# ---- lessons e and f: work, J/mol ----------------------------------------
# [start: work]
def isothermal(r, T=TF):
    return R * T * math.log(r)


def isentropic(r, T=TF, stages=1):
    return stages * R * T / K * (r**(K / stages) - 1)


def lobe(r, T=TF):
    """Ideal lobe machine: volume carried unchanged, then pushed out."""
    return R * T * (r - 1)
# [end: work]


def follow_isothermal(P1, PL, Pa=P0):
    """Mean work / RT per mole when the pump follows a bed from P1 to PL
    that gives off equal moles for equal pressure steps."""
    def f(P):
        return P * (1 + math.log(Pa / P))
    return (f(P1) - f(PL)) / (P1 - PL)


def follow_isentropic(P1, PL, Pa=P0):
    """The same with isentropic work; gas above Pa needs no work."""
    top = min(P1, Pa)

    def f(P):
        return Pa**K * P**(1 - K) / (1 - K) - P
    return (f(top) - f(PL)) / K / (P1 - PL)


def runs(name="cycle_runs.csv"):
    with open(os.path.join(HERE, "expected", name),
              encoding="utf-8") as fh:
        return {r["name"]: {k: (x if k == "name" else float(x))
                            for k, x in r.items()} for r in csv.DictReader(fh)}


def psa_energy(run, Pa, PH=6.0, extra=0.5):
    """kWh/Nm3; the product already has the delivery pressure."""
    return KWH * run["air_ratio"] * isentropic((PH + extra) / Pa) / ETA


def vpsa_energy(run, Pa, PH=1.5, PL=0.4, extra=0.1, machine="isentropic",
                P_tank=None, loss=0.0, P_out=P_DEL):
    """kWh/Nm3 of feed blower, vacuum pump and delivery booster; loss (bar)
    is the pressure lost between the bed and the pump."""
    f, w = run["air_ratio"], run["air_ratio"] - 1
    r1, r2 = (PH + extra) / Pa, Pa / (PL - loss)
    if machine == "isentropic":
        a, b = isentropic(r1) / ETA, isentropic(r2) / ETA
    elif machine == "follow":
        a, b = isentropic(r1) / ETA, R * TF * run["follow"] / ETA
    else:
        a, b = lobe(r1) / LOBE, lobe(r2) / LOBE
    c = isentropic(P_out / (P_tank or PH - 0.1), stages=2) / ETA_B
    return KWH * f * a, KWH * w * b, KWH * c


# ---- lesson h ---------------------------------------------------------------
def crf(i, n):
    return i * (1 + i)**n / ((1 + i)**n - 1)


def premium(load=None):
    """USD per Nm3 of oxygen gas: extra capital of the VPSA plant."""
    return (crf(constant("real_discount_rate"), constant("psa_life"))
            * constant("ch18_capital_premium")
            * constant("psa_capital_per_capacity")
            / (8760 * (load or constant("ch18_load_factor"))))


def down(tau, m=2):
    """Extra share of time without product: m more machines in series."""
    a = constant("ch18_machine_mtbf")
    return m * tau / a


def down_pair(tau, beta=0.0, nv=3, np=1):
    """The same for two trains, each large enough alone. A share beta of
    the failures stops both; the others are independent. nv and np are the
    machines whose failure stops a VPSA and a PSA train."""
    x = tau / constant("ch18_machine_mtbf")
    return beta * (nv - np) * x + (1 - beta)**2 * (nv**2 - np**2) * x * x


def net(de, tau, m=2):
    """Gain per Nm3 (USD) without the fixed service cost."""
    return (de * constant("ch18_electricity_price") - premium()
            - down(tau, m) * constant("ch18_backup_price"))


def break_flow(de, tau):
    g = net(de, tau)
    return constant("ch18_fixed_service") / 8760 / g if g > 0 else math.inf


def service(flow, machines=2):
    """USD per Nm3: maintenance of the extra machines, mean flow Nm3/h."""
    return constant("ch18_fixed_service") * machines / 2 / (8760 * flow)


def left(de, flow=math.inf, price=None, machines=2, load=None):
    """USD per Nm3 left for the repairs."""
    return (de * (price or constant("ch18_electricity_price"))
            - premium(load)
            - (0 if flow == math.inf else service(flow, machines)))


def longest_repair(de, flow=math.inf, m=2, price=None):
    """Mean repair time (h) at which one VPSA train and one PSA train cost
    the same."""
    return (constant("ch18_machine_mtbf") / m * left(de, flow, price)
            / constant("ch18_backup_price"))


def longest_pair(G, beta=0.0, nv=3, np=1):
    """Mean repair time (h) at which down_pair costs G (USD/Nm3)."""
    a = (1 - beta)**2 * (nv**2 - np**2)
    b, c = beta * (nv - np), G / constant("ch18_backup_price")
    return (constant("ch18_machine_mtbf")
            * (-b + math.sqrt(b * b + 4 * a * c)) / (2 * a))


def hospital():
    """The plant of the book in Herat: two trains, both kinds with a delivery
    booster up to the stop pressure of the tank. One more machine a train.
    The booster of a PSA train has a bypass: its failure stops nothing."""
    d = lambda k: read("design", k)                          # noqa: E731
    r, Pa, P_out = runs(), altitude(980), d("oxygen_tank_stop")
    tau, beta = d("train_mttr"), d("train_common_cause")
    p, v = r["psa_herat"], r["vpsa"]
    pc = dict(p, air_ratio=0.93 / (YO * d("recovery_design")))
    vc = dict(v, air_ratio=0.93 / (YO * .57))
    rows = []
    for name, x, y, flow in (
            ("simulator, design day", p, v, "demand_design_average"),
            ("simulator, first year", p, v, "demand_base_average"),
            ("psi 0.60 and 0.57", p, vc, "demand_design_average"),
            ("psi 0.45 and 0.57", pc, vc, "demand_design_average")):
        V, load = d(flow), d(flow) / d("plant_capacity")
        ep = psa_energy(x, Pa) + d("delivery_booster_energy")
        ev = sum(vpsa_energy(y, Pa, machine="lobe", P_out=P_out))
        G = left(ep - ev, V, machines=2, load=load)
        fail = down_pair(tau, beta) * constant("ch18_backup_price")
        rows.append(dict(
            name=name, V=V, load=load, ep=ep, ev=ev,
            power=(ep - ev) * constant("ch18_electricity_price"),
            capital=premium(load), service=service(V, 2), G=G, fail=fail,
            g=G - fail, year=(G - fail) * V * 8760,
            tau=longest_pair(G, beta) if G > 0 else 0.0))
    return rows


# ---- output -------------------------------------------------------------------
def save_csv(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", name)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.5g}" if isinstance(x, float) else x for x in r]
                     for r in rows])


def out(name, lines):
    write_output(__file__, name, [w for x in lines for w in textwrap.wrap(
        x, 78, subsequent_indent="      ")])


def lesson_a():
    n6, n1 = content(6, B_AIR), content(1, B_AIR)
    pe = pressure((n6 + n1) / 2, B_AIR)
    x, y = B_AIR * 6, B_AIR
    c = V + QM * B_AIR - (n6 + n1) / 2 * B_AIR
    lines = [
        f"b_N {BN:.5f}, b_O {BO:.6f}, B (air) {B_AIR:.5f} 1/bar;"
        f" v {V:.6f} mol/(kg bar)",
        f"6 bar: voids {6 * V:.4f}, surface {QM * x / (1 + x):.4f},"
        f" N {n6:.4f} mol/kg",
        f"1 bar: voids {V:.4f}, surface {QM * y / (1 + y):.4f}, N {n1:.4f}",
        f"mean {(n6 + n1) / 2:.4f}; c {c:.4f};"
        f" root {math.sqrt(c * c + 4 * V * B_AIR * (n6 + n1) / 2):.4f}",
        f"P_e {pe:.4f} bar (straight isotherm 3.5)",
        f"vented without / with: {n6 - n1:.4f} / {(n6 - n1) / 2:.4f} mol/kg",
        f"one bed vented only to P_e: pressure span {(pe - 1) / 5:.4f}",
        f"slope of N at 1 and 6 bar: {V + QM * y / 1 / (1 + y)**2:.4f}"
        f" {V + QM * B_AIR / (1 + x)**2:.4f}"]
    for a, z in ((1.5, 0.4), (4.9, 0.9)):
        q = pressure((content(a, B_AIR) + content(z, B_AIR)) / 2, B_AIR)
        lines.append(f"{a} and {z} bar: N {content(a, B_AIR):.4f}"
                     f" {content(z, B_AIR):.4f}, P_e {q:.4f}, mean"
                     f" {(a + z) / 2:.3f}")
    ox = pressure((content(6, BO) + content(1, BO)) / 2, BO)
    lines.append(f"6 and 1 bar, beds full of oxygen: P_e {ox:.4f} bar")
    r = runs()
    for k in ("psa", "eq_4", "eq_long"):
        q = r[k]
        lump = pressure((content(q["P_high"], B_AIR)
                         + content(q["P_low"], B_AIR)) / 2, B_AIR)
        lines.append(f"simulator {k}: {q['P_eq_from']:.2f} and"
                     f" {q['P_eq_to']:.2f} bar after the step; one-gas"
                     f" balance {lump:.2f}")
    out("a_pressure", lines)
    save_csv("ch18-content.csv", ["P", "n", "line"],
             [(p / 20, content(p / 20, B_AIR),
               n1 + (p / 20 - 1) * (n6 - n1) / 5) for p in range(0, 141)])


def lesson_b():
    r = runs()
    lines = ["case        recov.  air/prod  zeolite  product  kWh/Nm3 steady"]
    names = ["noeq_p1", "noeq_p2", "noeq_p3", "noeq_p4", "eq_0.25", "eq_0.5",
             "psa", "eq_2", "eq_4", "eq_long"]
    for k in names:
        q = r[k]
        lines.append(f"{k:10s} {q['recovery']:7.4f} {q['air_ratio']:8.2f}"
                     f" {q['bed_size']:8.2f} {q['product']:8.3f}"
                     f" {q['energy_psa']:8.3f} {q['steady']:4.0f}"
                     f"  {q['P_eq_from']:.2f} {q['P_eq_to']:.2f}")
    best = max((r[k] for k in names if k.startswith("noeq")),
               key=lambda q: q["product"])
    q = r["psa"]
    lines += [f"best without equalisation: {best['name']}",
              f"recovery x {q['recovery'] / best['recovery']:.3f}, air x"
              f" {q['air_ratio'] / best['air_ratio']:.3f}, zeolite x"
              f" {q['bed_size'] / best['bed_size']:.3f}, energy x"
              f" {q['energy_psa'] / best['energy_psa']:.3f}"]
    n = q["product"] * 43 / (best["product"] * 40)
    lines.append(f"half cycle 40 -> 43 s: time x {43 / 40:.4f}, product per"
                 f" cycle x {n:.4f}, zeolite x {43 / 40 / n:.4f}")
    for k in ("eq_4_p0.5", "eq_4_p0.75", "eq_4"):
        lines.append(f"fourfold valve, purge valve {k[6:] or '1'}: recovery"
                     f" {r[k]['recovery']:.4f}, zeolite"
                     f" {r[k]['bed_size']:.2f}, purge/feed"
                     f" {r[k]['purge_ratio']:.2f}")
    lines += lift_lines(("noeq_p3", "psa", "eq_2", "eq_4"))
    for k in (best["name"], "psa", "eq_2"):
        q = r[k]
        f = 0.93 * 1 / (YO * q["recovery"])
        yw = YO * (1 - q["recovery"]) / (1 - q["recovery"] * YO / 0.93)
        lines.append(f"{k}: air ratio by the balance {f:.3f}; O2 in the"
                     f" waste {100 * yw:.2f} %")
    out("b_gain", lines)
    base = best
    rows = [(0.0, 1.0, 1.0)]
    for x in (0.25, 0.5, 1, 2, 4):
        q = r["psa" if x == 1 else f"eq_{x}"]
        rows.append((float(x), q["recovery"] / base["recovery"],
                     q["bed_size"] / base["bed_size"]))
    save_csv("ch18-valve.csv", ["x", "psi", "bsf"], rows)


def lift_lines(names):
    q = runs("lift_runs.csv")
    return ["u/u_mf largest: " + n + " " + ", ".join(
        f"{s} {q[n][s]:.2f} (u {q[n]['u_' + s]:.2f} at {q[n]['P_' + s]:.2f}"
        " bar)" for s in ("pressurise", "adsorb", "equalise")) for n in names]


def lesson_c():
    lines = ["m  vented share  beds at least  pressures curved | straight"]
    for m in range(5):
        a = ladder(6, 1, m, B_AIR)
        s = [6 - 5 * k / (m + 1) for k in range(m + 2)]
        lines.append(f"{m}     {1 / (m + 1):.3f}         {m + 1}         "
                     + " ".join(f"{p:.2f}" for p in a) + " | "
                     + " ".join(f"{p:.2f}" for p in s))
    lines += ["next saving 1/(m(m+1)): " + ", ".join(
        f"{1 / (m * (m + 1)):.4f}" for m in range(1, 5))]
    ta, te = 40.0, 3.0
    for m in range(4):
        lines.append(f"m={m}: half cycle {ta} s + {m} x {te} s, zeolite x"
                     f" {(ta + m * te) / ta:.3f}")
    lines += ["published, Fuderer: 86 against 81 % (m 3 against 2)",
              f"  loss {1 - .86:.2f} against {1 - .81:.2f}, ratio"
              f" {.14 / .19:.3f}"]
    out("c_ladder", lines)
    rows = []
    for m, x0 in enumerate((0.0, 3.2, 7.4, 12.6)):
        for k, p in enumerate(ladder(6, 1, m, B_AIR)):
            rows.append((x0 + k, p, k > m))
    save_csv("ch18-ladder.csv", ["x", "P"], [r[:2] for r in rows])
    save_csv("ch18-ladder-a.csv", ["x", "P"], [r[:2] for r in rows if not r[2]])
    save_csv("ch18-ladder-b.csv", ["x", "P"], [r[:2] for r in rows if r[2]])


def lesson_d():
    lines = [f"B for air composition {B_AIR:.4f} 1/bar"]
    for a, z in ((6.0, 1.0), (1.5, 0.4), (1.5, 0.3), (1.5, 0.5), (2.0, 0.4)):
        s = swing(a, z)
        dq = content(a, B_AIR, 0) - content(z, B_AIR, 0)
        close = V * (1 + B_AIR * a) * (1 + B_AIR * z) / (QM * B_AIR)
        lines.append(f"{a} to {z}: total surface {dq:.4f}, voids"
                     f" {s['voids']:.4f} mol/kg, ratio {s['voids'] / dq:.4f}"
                     f" (closed form {close:.4f}), P ratio {a / z:.2f}")
        lines.append(f"   N2 {s['dq']:.4f}, light {s['do']:.4f}; loss of"
                     f" light gas: surface {s['surface']:.4f}, voids"
                     f" {s['void']:.4f}, sum {s['surface'] + s['void']:.4f}")
    r = runs()
    lines.append("runs: name  P_H P_L recovery air zeolite argon steady")
    for k, q in r.items():
        if k.startswith("vpsa") or k.startswith("psa"):
            lines.append(f"{k:16s} {q['P_high_set']:.2f} {q['P_low_set']:.3f}"
                         f" {q['recovery']:.4f} {q['air_ratio']:.3f}"
                         f" {q['bed_size']:.2f} {q['argon']:.4f}"
                         f" {q['steady']:.0f}")
    lines += lift_lines(("vpsa", "vpsa_noeq", "vpsa_low_0.3",
                         "vpsa_low_0.6"))
    out("d_vacuum", lines)
    save_csv("ch18-swing.csv", ["P", "q"], [
        (p / 20, content(p / 20, B_AIR, 0)) for p in range(0, 141)])


def lesson_e():
    r = runs()
    p, v = r["psa"], r["vpsa"]
    RT = R * TF
    lines = [f"RT {RT:.1f} J/mol; kWh/Nm3 per J/mol {KWH:.5e}"]
    for a, b in ((P0, 6.5), (P0, 1.6), (0.4, P0), (P0, 6.0), (P0, 1.5)):
        q = b / a
        lines.append(f"{a:.3f} -> {b:.3f}: r {q:.4f}, ln r"
                     f" {math.log(q):.4f}, isoth. {isothermal(q):.0f},"
                     f" isentr. {isentropic(q):.0f}, lobe {lobe(q):.0f}")
    qb = P_DEL / 1.4
    lines.append(f"booster 1.4 -> {P_DEL}: r {qb:.3f}, two stages"
                 f" {isentropic(qb, stages=2):.0f} J/mol")
    e1 = psa_energy(p, P0)
    a, b, c = vpsa_energy(v, P0)
    la, lb, lc = vpsa_energy(v, P0, machine="lobe")
    fa, fb, fc = vpsa_energy(v, P0, machine="follow")
    lines += [
        f"PSA  air/product {p['air_ratio']:.3f}: {e1:.4f} kWh/Nm3",
        f"VPSA air/product {v['air_ratio']:.3f}: feed {a:.4f} pump {b:.4f}"
        f" booster {c:.4f} sum {a + b + c:.4f}",
        f"  without booster {a + b:.4f}; saving {1 - (a + b) / e1:.4f}, with"
        f" booster {1 - (a + b + c) / e1:.4f}",
        f"lobe: feed {la:.4f} pump {lb:.4f} booster {lc:.4f} sum"
        f" {la + lb + lc:.4f}; saving {1 - (la + lb + lc) / e1:.4f}",
        f"pump follows the bed: pump {fb:.4f} sum {fa + fb + fc:.4f}; saving"
        f" {1 - (fa + fb + fc) / e1:.4f}; share {fb / b:.4f}",
        f"  share of work of the lobe pump that follows"
        f" {v['lobe_follow'] / (P0 / 0.4 - 1):.4f}",
        f"PSA with recovery of VPSA: {e1 * v['air_ratio'] / p['air_ratio']:.4f}",
        f"fine grid: recovery of the PSA base case 0.6115 instead of"
        f" {p['recovery']:.4f}: {e1 * p['recovery'] / .6115:.4f}",
        f"PATH 2021: 1 - 0.39/1.2 = {1 - .39 / 1.2:.4f}; with our booster"
        f" {1 - (.39 + c) / 1.2:.4f}",
        f"pilot (Entropy 2018) 3211 MJ/t O2: {3211 / 3600 * 1.4290:.3f}"
        f" kWh per Nm3 O2, x 0.94 = {3211 / 3600 * 1.4290 * .94:.3f}",
        "sweeps: name, isentropic sum, lobe sum (with booster)"]
    for k, q in r.items():
        if k.startswith("vpsa"):
            x = [sum(vpsa_energy(q, P0, q["P_high_set"], q["P_low_set"],
                                 machine=m)) for m in ("isentropic", "lobe")]
            lines.append(f"{k:16s} {q['P_high_set'] / q['P_low_set']:.2f}"
                         f" {x[0]:.4f} {x[1]:.4f} {q['steady']:.0f}")
    low = dict(v, air_ratio=0.93 / (YO * .57))
    for m in ("isentropic", "lobe"):
        x = vpsa_energy(low, P0, machine=m)
        lines.append(f"VPSA with the published recovery 0.57, {m}: air"
                     f" {low['air_ratio']:.2f}, {x[0]:.4f} + {x[1]:.4f} +"
                     f" {x[2]:.4f} = {sum(x):.4f}; saving"
                     f" {1 - sum(x) / e1:.4f}")
    x = sum(vpsa_energy(r["vpsa_noeq_p2"], P0, machine="follow"))
    lines.append(f"pump follows the bed, no equalisation: {x:.4f} against"
                 f" {fa + fb + fc:.4f} with it")
    psi_d = read("design", "recovery_design")
    e2 = psa_energy(dict(p, air_ratio=0.93 / (YO * psi_d)), P0)
    lines.append(f"PSA with the design recovery {psi_d}: air"
                 f" {0.93 / (YO * psi_d):.2f}, {e2:.4f}")
    for m in ("isentropic", "lobe"):
        x = sum(vpsa_energy(low, P0, machine=m))
        lines.append(f"  both cautious, {m}: {x:.4f}, saving"
                     f" {1 - x / e2:.4f}")
        for loss in (.05, .1):
            y = sum(vpsa_energy(v, P0, machine=m, loss=loss))
            lines.append(f"  suction loss {loss} bar, {m}: {y:.4f}, saving"
                         f" {1 - y / e1:.4f}")
    out("e_energy", lines)
    save_csv("ch18-bars.csv", ["i", "feed", "pump", "boost"], [
        (0, e1, 0.0, 0.0), (1, a, b, c), (2, la, lb, lc)])
    return e1, a + b + c, la + lb + lc


def lesson_f():
    rho = 0.4 / P0
    lines = [
        f"rho {rho:.4f}, ln(1/rho) {math.log(1 / rho):.4f}",
        f"mean isothermal work/RT, from P0 to 0.4: "
        f"{follow_isothermal(P0, .4):.4f}, held at 0.4: "
        f"{math.log(P0 / .4):.4f}, share"
        f" {follow_isothermal(P0, .4) / math.log(P0 / .4):.4f}",
        f"isentropic: {follow_isentropic(P0, .4):.4f} and"
        f" {((P0 / .4)**K - 1) / K:.4f}"]
    for q in (1.1, 1.58, P0 / .5, P0 / .4, P0 / .3, 4.0, 6.4):
        s = isentropic(q) / lobe(q)
        lines.append(f"r {q:.3f}: isentropic/RT {isentropic(q) / R / TF:.4f}"
                     f" lobe/RT {q - 1:.4f} ratio {s:.4f} x {LOBE} ="
                     f" {s * LOBE:.3f}")
    r = runs()["vpsa"]
    f = 1 * CN / 3600                       # mol/s of 1 Nm3/h
    air = f * r["air_ratio"] * R * TF / (P0 * BAR) * 3600
    pump = f * (r["air_ratio"] - 1) * R * TF / (.4 * BAR) * 3600
    psa = f * runs()["psa"]["air_ratio"] * R * TF / (P0 * BAR) * 3600
    for q in (P0 / .5, P0 / .4, P0 / .3):
        lines.append(f"lobe, r {q:.2f}: warmer by {K * TF * (q - 1):.0f} K")
    lines += [f"mean isentropic work/RT, following {runs()['vpsa']['follow']:.3f}"
              f" / {isentropic(P0 / .4) / R / TF:.3f}"]
    lines += [f"per Nm3/h product: PSA air {psa:.2f} m3/h; VPSA air"
              f" {air:.2f}, pump at 0.4 bar {pump:.2f} m3/h",
              f"  for 20 Nm3/h: {20 * psa:.0f}, {20 * air:.0f},"
              f" {20 * pump:.0f} m3/h"]
    # published design, US 5,415,683, Table I, 90 % O2, 290 K
    mol = 907.185e3 / 31.9988 / 86400       # mol O2/s of one short ton/day
    for case, PH, Pf, PL, psi, kw in ((1, 1.448, 1.14, .345, .57, 11.8),
                                      (3, 1.40, 1.07, .50, .49, 11.0)):
        nf = 1 / (YO * psi)
        nw = nf - 1 / .9
        a = nf * isentropic(PH / P0, 290) / .73
        c = isentropic(6.529 / PH, 290, 2) / .77 / .9
        hi = nw * isentropic(P0 / PL, 290) / .55
        lo = nw * R * 290 * follow_isentropic(Pf, PL) / .55
        lines.append(f"  w feed {isentropic(PH / P0, 290):.0f}, booster"
                     f" {isentropic(6.529 / PH, 290, 2):.0f}, pump"
                     f" {isentropic(P0 / PL, 290):.0f} or"
                     f" {R * 290 * follow_isentropic(Pf, PL):.0f} J/mol;"
                     f" {mol:.4f} mol/s of O2 is one short ton a day")
        lines.append(f"patent case {case}: feed {nf:.3f}, waste {nw:.3f} mol/"
                     f"mol O2; kW/TPD feed {a * mol / 1e3:.2f} booster"
                     f" {c * mol / 1e3:.2f} pump {lo * mol / 1e3:.2f} to"
                     f" {hi * mol / 1e3:.2f}")
        lines.append(f"   sum {(a + c + lo) * mol / 1e3:.2f} to"
                     f" {(a + c + hi) * mol / 1e3:.2f}, printed {kw}; ="
                     f" {kw / mol * KWH * 1e3 * .9:.3f} kWh/Nm3 of 90 % gas")
    out("f_machines", lines)
    path = [0.4 + (P0 - 0.4) * i / 40 for i in range(41)]
    save_csv("ch18-lobepv.csv", ["v", "p"], [(0.0, P0), (0.0, 0.4)] + [
        ((0.4 / p)**(1 / 1.4), p) for p in path])


def altitude(h):
    return P0 * (1 - 0.0065 * h / 288.15)**5.2559


def lesson_g():
    r = runs()
    p, v = r["psa"], r["vpsa"]
    lines, base = [], None
    for place, h, k in (("sea", 0, "psa"), ("Herat", 980, "psa_herat"),
                        ("Kabul", 1790, "psa_kabul")):
        Pa = altitude(h)
        a = vpsa_energy(v, Pa)
        lo = vpsa_energy(v, Pa, machine="lobe")
        now = (psa_energy(p, Pa), psa_energy(r[k], Pa), sum(a), sum(lo))
        base = base or now
        lines += [f"{place}: P0 {Pa:.4f} bar; r PSA {6.5 / Pa:.3f}, feed"
                  f" {1.6 / Pa:.3f}, vacuum {Pa / .4:.3f}",
                  f"  PSA same recovery {now[0]:.4f} ({now[0] / base[0]:.4f});"
                  f" own run (recovery {r[k]['recovery']:.4f}, zeolite"
                  f" {r[k]['bed_size']:.2f}) {now[1]:.4f}"
                  f" ({now[1] / base[1]:.4f})",
                  f"  VPSA feed {a[0]:.4f} pump {a[1]:.4f} sum {now[2]:.4f}"
                  f" ({now[2] / base[2]:.4f}); lobe {now[3]:.4f}"
                  f" ({now[3] / base[3]:.4f})",
                  f"  volume x {P0 / Pa:.4f}"]
    out("g_altitude", lines)
    rows = []
    for h in range(0, 3001, 100):
        Pa = altitude(h)
        rows.append((h, psa_energy(p, Pa) / base[0],
                     sum(vpsa_energy(v, Pa)) / base[2]))
    save_csv("ch18-altitude.csv", ["h", "psa", "vpsa"], rows)


def lesson_h(e1, ev, el):
    de = e1 - el
    ce = constant("ch18_electricity_price")
    i, n = constant("real_discount_rate"), constant("psa_life")
    lines = [f"de {de:.4f} (lobe), {e1 - ev:.4f} (isentropic) kWh/Nm3;"
             f" worth {de * ce:.5f} USD/Nm3",
             f"CRF {crf(i, n):.5f}; extra capital {premium():.5f} USD/Nm3",
             f"left before failures {de * ce - premium():.5f}",
             f"longest mean repair time {longest_repair(de):.1f} h (lobe),"
             f" {longest_repair(e1 - ev):.1f} h (isentropic)"]
    for tau in (12, 24, 48, 240):
        lines.append(f"repair {tau} h: down {down(tau):.4f}, cost"
                     f" {down(tau) * constant('ch18_backup_price'):.5f}, net"
                     f" {net(de, tau):+.5f} USD/Nm3, break-even flow"
                     f" {break_flow(de, tau):.1f} Nm3/h")
    for V20 in (20, 200):
        lines.append(f"mean flow {V20}: electricity saved per year"
                     f" {de * V20 * 8760:.0f} kWh = {de * V20 * 8760 * ce:.0f}"
                     f" USD; extra capital {premium() * V20 * 8760:.0f} USD")
    for V20 in (20, 200):
        lines.append(f"mean flow {V20}: service {service(V20):.5f}, left"
                     f" {left(de, V20):.5f} USD/Nm3; longest repair"
                     f" {longest_repair(de, V20):.1f} h")
        G = left(de, V20, machines=4)
        lines.append(f"  two trains, four machines: left {G:.5f}, longest"
                     f" repair {longest_pair(G):.0f} h, with a common share"
                     f" of 0.1 {longest_pair(G, 0.1):.0f} h")
    r = runs()
    Pa, v = altitude(980), r["vpsa"]
    low = dict(v, air_ratio=0.93 / (YO * .57))
    old = psa_energy(dict(v, air_ratio=0.93 / (
        YO * read("design", "recovery_design"))), P0)
    for name, d2 in (
            ("Herat", psa_energy(r["psa_herat"], Pa)
             - sum(vpsa_energy(v, Pa, machine="lobe"))),
            ("sea, VPSA 0.57", e1 - sum(vpsa_energy(low, P0, machine="lobe"))),
            ("sea, VPSA 0.57, PSA 0.45",
             old - sum(vpsa_energy(low, P0, machine="lobe")))):
        lines.append(f"{name}: de {d2:.4f}, worth {d2 * ce:.4f}, left"
                     f" {left(d2, 20):.4f}, longest repair"
                     f" {longest_repair(d2, 20):.1f} h")
    lines.append("the hospital, two trains, Herat (USD/Nm3):")
    for q in hospital():
        lines.append(f"{q['name']}: V {q['V']:.2f}, load {q['load']:.4f}, e"
                     f" {q['ep']:.4f} {q['ev']:.4f}; power {q['power']:.4f},"
                     f" capital {q['capital']:.4f}, service"
                     f" {q['service']:.4f}, left {q['G']:.4f}, failures"
                     f" {q['fail']:.4f}, gain {q['g']:+.4f} ="
                     f" {q['year']:+.0f} USD/yr; longest repair"
                     f" {q['tau']:.0f} h")
    lines.append(f"price 0.30, flow 20: left {left(de, 20, .30):.5f}, longest"
                 f" repair {longest_repair(de, 20, price=.30):.1f} h; price"
                 f" 0.10: left {left(de, 20, .10):.5f}")
    lines.append(f"smallest price that pays at flow 20 without failures"
                 f" {(premium() + service(20)) / de:.4f} USD/kWh")
    a = 4000 / (4000 + 24)
    lines += [f"one machine, 24 h: A {a:.5f}; three in series {a**3:.5f}",
              f"price of 0.12 USD/kWh: left {de * .12 - premium():.5f}; of"
              f" 0.30: longest repair"
              f" {4000 / 2 * (de * .30 - premium()) / 1.35:.0f} h"]
    out("h_choice", lines)
    save_csv("ch18-choice.csv", ["tau", "small", "large"], [
        (t, 1000 * (net(de, t) - service(20)),
         1000 * (net(de, t) - service(200))) for t in range(0, 101, 2)])
    return de


def examples(e1, ev, el):
    r = runs()
    pe = ladder(4.9, 0.9, 1, B_AIR)
    lines = [f"1: 4.9/0.9 bar, x {B_AIR * 4.9:.4f} {B_AIR * .9:.4f}, N"
             f" {content(4.9, B_AIR):.4f} {content(.9, B_AIR):.4f}, mean"
             f" {(content(4.9, B_AIR) + content(.9, B_AIR)) / 2:.4f}, P_e"
             f" {pe[1]:.4f}"]
    m2 = ladder(1.5, 0.4, 2, B_AIR)
    lines.append("2: 1.5/0.4 bar, two steps: "
                 + " ".join(f"{p:.4f}" for p in m2) + "; N "
                 + " ".join(f"{content(p, B_AIR):.4f}" for p in m2))
    # example 3: ratio 1.4/0.5, air ratio 7, Kabul
    Pa = altitude(1790)
    f, w = lobe(1.5 / Pa) / LOBE, lobe(Pa / .5) / LOBE
    c = isentropic(5 / 1.3, stages=2) / ETA_B
    lines.append(f"3: Kabul {Pa:.4f}: r {1.5 / Pa:.4f} {Pa / .5:.4f}; J/mol"
                 f" {f:.0f} {w:.0f} {c:.0f}; sum {7 * f + 6 * w + c:.0f}"
                 f" = {KWH * (7 * f + 6 * w + c):.4f} kWh/Nm3")
    nu = 0.93 / (YO * .65)
    parts = (nu * isentropic(1.6 / P0) / ETA,
             (nu - 1) * isentropic(P0 / .5) / ETA,
             isentropic(P_DEL / 1.4, stages=2) / ETA_B)
    lines.append(f"ex: psi 0.65, 1.5/0.5 bar: air {nu:.3f}; "
                 + " + ".join(f"{KWH * x:.4f}" for x in parts)
                 + f" = {KWH * sum(parts):.4f} kWh/Nm3")
    add = KWH * isentropic(P_DEL / 1.3, stages=2) / ETA_B
    lines.append(f"ex: offers: booster 1.3 to 5 bar {add:.4f}; per O2"
                 f" {(.42 + add) / .9:.4f} against {.95 / .93:.4f}")
    a1, a4 = tank_share(1), tank_share(4)
    lines.append(f"ex: tank as large as a bed: share {a1:.4f}, P"
                 f" {6 - 5 * a1:.3f}; four times: {a4:.4f}")
    lines += [
        "ex: isothermal, air ratio 6: d e per 1 % of P0, VPSA"
        f" {R * TF * .01:.1f} J/mol, PSA {6 * R * TF * .01:.1f} J/mol",
        f"ex: mean work follow, isothermal, to 0.5 bar"
        f" {follow_isothermal(P0, .5):.4f} against {math.log(P0 / .5):.4f},"
        f" share {follow_isothermal(P0, .5) / math.log(P0 / .5):.4f}",
        f"ex: equal lobe/isentropic at r 2: {1.0 / (3.5 * (2**K - 1)):.4f}",
        f"ex: void/surface at 3 to 1: "
        f"{V * (1 + 3 * B_AIR) * (1 + B_AIR) / QM / B_AIR:.4f}",
        f"ex: equalise two straight beds, masses 2:1, 6/1: {(2 * 6 + 1) / 3:.4f}",
        f"ex: vented share m=3 against m=1: {0.25 / 0.5:.2f}",
        f"ex: psi 0.50 -> 0.62: air {1 - .5 / .62:.4f}",
        f"ex: ratio 0.25 tank: P after filling a tank of straight content"
        f" equal to a bed: {(6 + 1) / 2}"]
    out("m_examples", lines)
    rec = lambda v, unit, note: dict(           # noqa: E731
        value=v, unit=unit, note=note, tag="computed",
        source="companion/ch18/better.py", retrieved="2026-12-25")
    p, q = r["psa"], r["vpsa"]
    publish("ch18", {
        "pressure_after_equalisation": rec(
            round(pressure((content(6, B_AIR) + content(1, B_AIR)) / 2,
                           B_AIR), 3), "bar",
            "two equal beds with air at 6 and 1 bar, 23 C, one-gas balance"),
        "psa_energy": rec(round(e1, 3), "kWh/Nm3",
                          "simulator, 6 bar, 93 %, sea level, efficiency 0.65,"
                          " delivered at 5 bar"),
        "vpsa_energy": rec(round(ev, 3), "kWh/Nm3",
                           "simulator, 1.5/0.4 bar, 93 %, sea level, with"
                           " booster to 5 bar, efficiency 0.65"),
        "vpsa_energy_lobe": rec(round(el, 3), "kWh/Nm3",
                                "the same with ideal lobe machines / 0.75"),
        "vpsa_recovery": rec(round(q["recovery"], 3), "",
                             "simulator, 20 cells, 1.5/0.4 bar, 93 %"),
        "vpsa_bed_size": rec(round(q["bed_size"], 2), "kg h/Nm3",
                             "zeolite of both beds, same run"),
        "recovery_without_equalisation": rec(
            round(max((x for k, x in r.items() if k.startswith("noeq")),
                      key=lambda x: x["product"])["recovery"], 3), "",
            "simulator, 20 cells, 6 bar, 93 %, best of four purge valves"),
        "longest_repair_time": rec(
            round(longest_repair(e1 - el, 20), 1), "h",
            "mean repair time above which VPSA loses; one train, mean flow"
            " 20 Nm3/h, example of lesson h")})


def main():
    lesson_a()
    lesson_b()
    lesson_c()
    lesson_d()
    e = lesson_e()
    lesson_f()
    lesson_g()
    lesson_h(*e)
    examples(*e)


if __name__ == "__main__":
    main()
