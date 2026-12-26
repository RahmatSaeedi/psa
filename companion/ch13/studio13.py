"""Chapter 13, design studio of Part 2: two offers of zeolite and the length of the bed.

    python companion/ch13/studio13.py            # tables, plot data; the cyclic beds from the stored state
    python companion/ch13/studio13.py --start    # continues the stored state until it repeats, an hour

Every offer, price and limit is invented for teaching. The formulas are those of chapters 9 to 13.
The second route is the cyclic bed of swing_bed.py with the data of the two offers: it knows neither the
mean temperature, nor the speed of the front, nor the length of unused bed that the formulas use.
"""
from __future__ import annotations

import importlib.util
import math
import os
import sys
import textwrap
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
from bookdata import ROOT, constant, write_output  # noqa: E402
import water  # noqa: E402

R, ATM = constant("gas_constant"), 101325.0
T_FEED = 298.15                                   # K
P_H, P_L = 6.0, 1.0                               # atm, absolute
Y_N = 0.7808
HIGH, LOW = (Y_N * P_H, (1 - Y_N) * P_H), (0.78, 0.22)      # atm of N2 and of O2 (with argon)
U, T_ADS, T_WASTE, T_CYCLE = 0.12, 12.0, 12.0, 28.0         # m/s, s
EPS, RHO, EPS_P, RHO_P, TAU, R_PORE = 0.38, 640.0, 0.33, 1035.0, 3.0, 60e-9
C_S, C_P = 1100.0, 29.1                           # J/(kg K), J/(mol K)
Y_LIMIT = 0.01                                    # N2 allowed at the outlet
RECOVERY, Y_P, Y_O2, EXTRA = 0.40, 0.95, 0.2095, 2.15       # last: delta - delta_0, K
HEIGHT = 0.95                                     # m, alumina and zeolite together
DEW, K_W, Q_W, D_LAYER, Y_MAX = 8.0, 35.0, 54000.0, 4.0, 1e-6
BLOW, P_BLOW = 0.40, 2.0                          # share of the waste that leaves in blowdown, its mean pressure
FLOW_MARGIN, K_MARGIN = 1.05, 0.5
MU = 1.84e-5
OFFERS = {
    "A": dict(q=2.70, bn=1.60, bo=0.110, Qn=26000.0, Qo=14000.0, d=1.8e-3),
    "B": dict(q=2.30, bn=0.62, bo=0.075, Qn=21000.0, Qo=13500.0, d=1.2e-3),
}


# [start: formulas]
def loadings(o, p, T):
    """N2 and O2 loadings (mol/kg) and both constants (1/atm): extended Langmuir, van 't Hoff."""
    bn, bo = (b * math.exp(Q / R * (1 / T - 1 / T_FEED)) for b, Q in ((o["bn"], o["Qn"]), (o["bo"], o["Qo"])))
    den = 1 + bn * p[0] + bo * p[1]
    return o["q"] * bn * p[0] / den, o["q"] * bo * p[1] / den, bn, bo


def swing(o, mean, start=0.0, passes=60, low=LOW):
    """The three relations of a bed that keeps its heat, repeated. Returns the list of temperature
    swings (K) and the states at the end of adsorption and of regeneration."""
    dT = [start]
    for _ in range(passes):
        hot, cold = loadings(o, HIGH, mean + dT[-1] / 2), loadings(o, low, mean - dT[-1] / 2)
        dT.append((o["Qn"] * (hot[0] - cold[0]) + o["Qo"] * (hot[1] - cold[1])) / C_S)
    return dT, hot, cold


def bed(o, mean, heat=True, low=LOW):
    """Length of bed for one offer at one mean temperature of the bed."""
    steps, hot, cold = swing(o, mean, passes=60 if heat else 1, low=low)
    c = P_H * ATM / R / T_FEED
    c_f, dq, q_f = Y_N * c, hot[0] - cold[0], hot[0]
    w = U * c_f / (EPS * c_f + RHO * dq)                              # front in the regenerated bed
    w_clean = U * c_f / (EPS * c_f + RHO * q_f)                       # front at the clean product end
    k, d_e, store = ldf(o, q_f / c_f)
    r = (1 + hot[3] * P_H) / (1 + hot[3] * P_H + (hot[2] - hot[3]) * HIGH[0])
    xi = Y_LIMIT / Y_N
    lag = (1 - (r * math.log(xi) - math.log(1 - xi)) / (1 - r)) / k   # t_st - t_b, constant gas velocity
    unused = w_clean * lag
    return dict(dT=steps[-1], steps=steps, hot=hot, cold=cold, dq=dq, w=w, w_clean=w_clean, k=k, d_e=d_e, store=store,
                r=r, lag=lag, equilibrium=w * T_ADS, unused=unused, length=w * T_ADS + unused,
                safe=FLOW_MARGIN * (w * T_ADS + unused / K_MARGIN), oxygen=hot[1] - cold[1],
                lost=(hot[1] - cold[1]) / dq / ((1 - Y_N) / Y_N))


def ldf(o, chord):
    """k (1/s), D_e (m2/s) and the storage ratio; resistance of the pores only."""
    d_m = constant("diffusion_n2_o2_a") * T_FEED ** constant("diffusion_n2_o2_s") / P_H * 1e-4
    d_k = 2 / 3 * R_PORE * math.sqrt(8 * R * T_FEED / math.pi / constant("molar_mass_nitrogen"))
    d_e, store = EPS_P / TAU / (1 / d_m + 1 / d_k), EPS_P + RHO_P * chord
    return 60 * d_e / store / o["d"] ** 2, d_e, store
# [end: formulas]


def bed_temperature():
    """Mean temperature (K) of the cold part of the bed: cold-spot law, delta_0 at the inlet."""
    back = Y_P / (RECOVERY * Y_O2) - 1
    return T_FEED - back * EXTRA, back


def guard():
    """Water of the feed, volumes, decay length and thickness of the guard layer."""
    cold, back = bed_temperature()
    feed = U * T_ADS * P_H * ATM / R / T_FEED                         # mol/m2 per cycle
    waste = feed * back / (1 + back)
    volumes = (feed / P_H) / (waste * (BLOW / P_BLOW + (1 - BLOW) / P_L))
    p_w = 0.6109 * math.exp(17.625 * DEW / (DEW + 243.04))            # kPa
    y_w = p_w / (P_H * ATM / 1e3)
    th = math.exp(Q_W / R * (1 / (cold - D_LAYER) - 1 / cold))
    ell = U * (1 + th * T_ADS / T_WASTE) / (K_W * (1 - th * volumes))
    q_w = water.zeolite(p_w, T_FEED)
    step = feed * y_w / RHO / q_w
    return dict(feed=feed, waste=waste, volumes=volumes, p_w=p_w, y_w=y_w, theta=th, ell=ell,
                thick=ell * math.log(y_w / Y_MAX), q_w=q_w, step=step, per_day=step * 86400 / T_CYCLE)


def ergun(o, p, T):
    """Coefficients of u and u^2 in Ergun's relation, gas density, and the velocity (m/s) that lifts the bed;
    p in atm, dry air. Numbers or arrays."""
    rho = p * ATM / R / T * constant("molar_mass_dry_air")
    a = 150 * MU * (1 - EPS)**2 / EPS**3 / o["d"]**2
    b = 1.75 * rho * (1 - EPS) / EPS**3 / o["d"]
    return a, b, rho, (-a + (a * a + 4 * b * RHO * constant("standard_gravity"))**0.5) / (2 * b)


def drop(o, u=U):
    """Pressure drop of the feed (Pa/m) and the lifting velocity, at the pressure of adsorption."""
    a, b, rho, lift = ergun(o, P_H, T_FEED)
    return a * u + b * u * u, lift, a, b, rho


def neglected(o, mean):
    """What task 3 leaves out, at one mean temperature: 1/k with the film (Wakao) and with axial dispersion,
    each over 1/k of the pores alone, and beta of chapter 12 with the length that it would give."""
    s, c = bed(o, mean), P_H * ATM / R / T_FEED
    d_m = constant("diffusion_n2_o2_a") * T_FEED ** constant("diffusion_n2_o2_s") / P_H * 1e-4
    rho = c * constant("molar_mass_dry_air")
    sh = 2 + 1.1 * (MU / rho / d_m)**(1 / 3) * (rho * U * o["d"] / MU)**0.6
    film = 1 + s["store"] * o["d"] / (6 * sh * d_m / o["d"]) * s["k"]
    w, v = s["w_clean"], U / EPS
    spread = 1 + ((0.45 + 0.55 * EPS) * d_m + v * o["d"] / 2) / (w * (v - w)) * s["k"]
    ahead = o["q"] * s["hot"][3] * P_H / (1 + s["hot"][3] * P_H)          # O2 on zeolite without nitrogen
    u_p = U - w * RHO * (s["hot"][0] + s["hot"][1] - ahead) / c
    beta = (u_p - w * EPS) / (U - w * EPS)
    rb, y = s["r"] * beta, Y_LIMIT / Y_N
    xi = beta * y / (1 - (1 - beta) * y)
    lag = (1 - (rb * math.log(xi) - math.log(1 - xi)) / (1 - rb)) / s["k"]
    return film, spread, beta, FLOW_MARGIN * (s["equilibrium"] + w * lag / K_MARGIN)


def solve(f, low, high):
    """Root of f between low and high, by halving."""
    for _ in range(60):
        mid = (low + high) / 2
        low, high = (mid, high) if (f(mid) > 0) == (f(low) > 0) else (low, mid)
    return (low + high) / 2


# ---------------------------------------------------------------- the second route: the cyclic bed
CASES = {"A3": ("A", 0.75, 30.0), "A4": ("A", 0.75, 40.0), "A3.5 long": ("A", 0.85, 35.0),
         "B2.5": ("B", 0.75, 25.0), "B3": ("B", 0.75, 30.0)}  # offer, metres of zeolite, purge in mol/m2 per cycle
LAYER, FLUX, CELL = 0.10, 20.0, 0.0125                   # m, mol/(m2 s), m
P_MID = 3.4                                              # atm, after the equalisation
SLOW, FAST = (7.0, 11.0, 10.0, 7.0, 3.0, 18.0), (2.0, 2.0, 10.0, 2.0, 2.0, 10.0)   # s; FAST would lift the bed
STORE = os.path.join(HERE, "studio13_start.npz")


def cyclic(name, state=None, cycles=10, tol=1e-9, fine=1, steps=SLOW):
    """swing_bed.run with the zeolite of an offer and the step times of the studio, on a private copy of the module.
    `fine` = 2 halves the cells. r["lift"]: largest upward velocity in the zeolite over the lifting velocity, per step."""
    offer, length, purge = CASES[name]
    o = OFFERS[offer]
    spec = importlib.util.spec_from_file_location("swing_bed_studio", os.path.join(HERE, "swing_bed.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.T_FEED, m.QMAX, m.HN, m.HO, m.CS_Z, m.RHO, m.Y_FEED = T_FEED, o["q"], o["Qn"], o["Qo"], C_S, RHO, Y_N
    m.EPS = EPS + (1 - EPS) * EPS_P                                           # gas between and inside the pellets
    m.B0N, m.B0O = (o[b] / ATM * math.exp(-o[Q] / R / T_FEED) for b, Q in (("bn", "Qn"), ("bo", "Qo")))
    s = bed(o, T_FEED)
    m.K_LDF = ldf(o, s["dq"] / ((HIGH[0] - LOW[0]) * ATM / R / T_FEED))[0]    # chord of the cycle
    m.STEPS, m.DT = steps, (0.1, 0.1, 0.25, 0.1, 0.1, 0.25)
    m.PATH = (ATM, P_MID * ATM, P_H * ATM, P_H * ATM, P_MID * ATM, ATM, ATM)
    lift = watch(m, o)
    r = m.run([LAYER], length=length, cells=round(length / CELL) * fine, feed=FLUX, purge=purge / steps[5],
              cycles=cycles, tol=tol, heat=(o["Qn"], o["Qo"]), state=state)
    r["lift"] = lift
    return m, r


def watch(m, o):
    """swing_bed.run does not return velocities. Its helper face_bend is called once in every pass, so a wrapper
    around it can read the flux, pressure and temperature of the moment. Kept: the largest ratio of each step."""
    import numpy as np
    keep, inside = [0.0] * 6, m.face_bend

    def wrapper(T, *rest):
        now = sys._getframe(1).f_locals
        first, p = now["extra"].max(), now["p_new"] / ATM                      # first face of the zeolite
        flux, warm = now["N"][0, first:], np.append(T[0, first - 1:], T[0, -1])[:-1]
        ratio = flux * R * warm / (p * ATM) / ergun(o, p, warm)[3]
        keep[now["s"]] = max(keep[now["s"]], float(ratio.max()))
        return inside(T, *rest)
    m.face_bend = wrapper
    return keep


def summary(m, r):
    net, y, rec, err = m.performance(r, 0)
    o, z = r["start"][0], r["z"] > 0
    return dict(feed=r["fwd"][0, o], product=net, purity=1 - y, recovery=rec, err=err, k=m.K_LDF,
                coldest=r["T_cold"][0, o:].min() - 273.15, warmest=r["T_hot"][0, o:].max() - 273.15,
                work=(r["q_hot"] - r["q_cold"])[0, z].mean(), drift=r["history"][-1].max(), lift=r["lift"])


def _start(job):
    name, fine, state = job
    for _ in range(40):                                               # 200 cycles at a time, to see it settle
        m, r = cyclic(name, state, cycles=200, tol=4e-4, fine=fine)
        state, s = r["state"], summary(m, r)
        if s["drift"] < 4e-4:
            break
    print(name, fine, s, flush=True)
    return name, fine, state


def make_start(names):
    """Continues the stored states until they repeat; the finer beds start from the stored coarse ones."""
    import numpy as np
    keep = dict(np.load(STORE)) if os.path.exists(STORE) else {}
    for fine in (1, 2):
        jobs = []
        for n in names:
            key = n if fine == 1 or f"{n} fine_0" not in keep else n + " fine"
            state = [keep[f"{key}_{j}"] for j in range(6)] if f"{key}_0" in keep else None
            wide = round((CASES[n][1] + LAYER) / CELL) * fine
            jobs.append((n, fine, state and [np.repeat(v, 2, axis=1) if v.ndim == 2 and v.shape[1] < wide else v for v in state]))
        print("cells of", 1000 * CELL / fine, "mm:", *(j[0] for j in jobs), flush=True)
        with ProcessPoolExecutor(min(6, len(jobs))) as pool:
            for name, _, state in pool.map(_start, jobs):
                keep.update({f"{name}{' fine' * (fine - 1)}_{j}": v for j, v in enumerate(state)})
                np.savez_compressed(STORE, **keep)


def stored(name, cycles=6, fine=1):
    import numpy as np
    keep = np.load(STORE)
    m, r = cyclic(name, [keep[f"{name}{' fine' * (fine - 1)}_{j}"] for j in range(6)], cycles=cycles, fine=fine)
    return summary(m, r)


def save(name, rows):
    write_output(__file__, name, [w for v in rows for w in textwrap.wrap(
        v, 78, subsequent_indent="      ", drop_whitespace=False, break_on_hyphens=False)])


def main():
    if "--start" in sys.argv:
        make_start(sys.argv[2:] or list(CASES))                       # all cases, or those that are named
    cold, back = bed_temperature()
    c = P_H * ATM / R / T_FEED
    rows = [f"feed: c {c:.1f} mol/m3, c_N {Y_N * c:.1f}; p_N {HIGH[0]:.3f}, p_O {HIGH[1]:.3f} atm; at P_L {LOW}",
            f"b_best = {1 / math.sqrt(HIGH[0] * LOW[0]):.3f} 1/atm",
            f"n_B/n_P = {back:.2f}; cold part of the bed {back * EXTRA:.1f} K below the feed: {cold - 273.15:.1f} C"]
    for name, o in OFFERS.items():
        q1 = o["q"] * o["bn"] / (1 + o["bn"])
        s = bed(o, T_FEED, heat=False)
        rows += [f"offer {name}: sheet, 1 atm N2, 25 C: {q1:.2f} mol/kg; b_N/b_O {o['bn'] / o['bo']:.1f}",
                 f"  constant 25 C: q_N {loadings(o, HIGH, T_FEED)[0]:.3f} - {loadings(o, LOW, T_FEED)[0]:.3f} = {s['dq']:.3f},"
                 f" O2 {loadings(o, HIGH, T_FEED)[1]:.4f} - {loadings(o, LOW, T_FEED)[1]:.4f} = {s['oxygen']:.4f} mol/kg, lost O2 {s['lost']:.3f}"]
    save("s_isotherm", rows)
    rows = []
    for name, o in OFFERS.items():
        for T in (T_FEED, cold, 323.15):
            s = bed(o, T)
            d1, d2 = s["steps"][1], s["steps"][2]
            kappa = (d1 - d2) / d1
            quick = swing(o, T, start=d1 / (1 + kappa), passes=1)
            rows += [f"offer {name}, mean {T - 273.15:.1f} C",
                     f"  first two passes {d1:.2f}, {d2:.2f} K; kappa {kappa:.3f}; estimate {d1 / (1 + kappa):.2f} K, exact {s['dT']:.2f} K",
                     f"  at 1st pass T_H {T - 273.15 + d1 / 2:.2f}, T_L {T - 273.15 - d1 / 2:.2f} C; at the estimate"
                     f" T_H {T - 273.15 + d1 / (1 + kappa) / 2:.2f}, T_L {T - 273.15 - d1 / (1 + kappa) / 2:.2f} C",
                     f"  b_N hot {s['hot'][2]:.4f}, cold {s['cold'][2]:.4f}; b_O hot {s['hot'][3]:.4f}, cold {s['cold'][3]:.4f} 1/atm",
                     f"  q_N {s['hot'][0]:.3f} - {s['cold'][0]:.3f} = {s['dq']:.4f}; with the estimate {quick[1][0] - quick[2][0]:.4f}"
                     f" ; O2 {s['oxygen']:.4f} mol/kg, lost O2 {s['lost']:.3f}",
                     f"  Lambda {s['store']:.2f}, D_e {s['d_e']:.3e} m2/s, k {s['k']:.3f} 1/s, r {s['r']:.3f}, t_st - t_b {s['lag']:.2f} s",
                     f"  w {s['w']:.4f}, at the clean end {s['w_clean']:.4f} m/s; w t {s['equilibrium']:.3f}, unused {s['unused']:.4f},"
                     f" L {s['length']:.3f}; with margins {s['safe']:.3f} m = {s['safe'] * RHO:.0f} kg/m2"]
    small = bed(dict(OFFERS["A"], d=OFFERS["B"]["d"]), cold)
    rows += [f"offer A with the pellet of B, cold bed: k {small['k']:.2f}, unused {small['unused']:.4f}, L {small['length']:.3f},"
             f" with margins {small['safe']:.3f} m"]
    save("s_length", rows)
    g = guard()
    rows = [f"feed {g['feed']:.1f}, waste {g['waste']:.1f} mol/m2 per cycle; V_H/V_L {g['volumes']:.4f}",
            f"p_w {g['p_w']:.3f} kPa, y_w {g['y_w']:.3e}; theta {g['theta']:.3f}, product {g['theta'] * g['volumes']:.3f}",
            f"decay length {100 * g['ell']:.3f} cm, ln {math.log(g['y_w'] / Y_MAX):.3f}, layer {100 * g['thick']:.2f} cm",
            f"no layer: 5A holds {g['q_w']:.1f} mol/kg; front {1e3 * g['step']:.4f} mm per cycle, {100 * g['per_day']:.1f} cm per day,"
            f" {0.75 / g['per_day']:.1f} days for 0.75 m, {0.85 / g['per_day']:.1f} for 0.85 m"]
    for name, o in OFFERS.items():
        dp, lift, a, b, rho = drop(o)
        rows.append(f"offer {name}: Ergun a {a:.0f}, b {b:.0f}, rho {rho:.2f}; {dp / 1e3:.2f} kPa/m, lifting velocity {lift:.3f} m/s, ratio {U / lift:.2f},"
                    f" with 5 % more flow {1.05 * U / lift:.2f}")
    save("s_water", rows)
    csv = ["t,A,B"]
    for t in range(0, 61, 2):
        csv.append(f"{t}," + ",".join(f"{100 * bed(OFFERS[n], 273.15 + t)['safe']:.2f}" for n in "AB"))
    with open(os.path.join(ROOT, "diagrams", "data", "ch13-studio.csv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(csv) + "\n")
    save("s_notes", notes(cold, back))
    rows = [f"cyclic bed: steps {SLOW} s: equalisation, filling, feed {FLUX:.0f} mol/(m2 s), equalisation, blowdown, purge;"
            f" 6.0, {P_MID}, 1.0 atm; {100 * LAYER:.0f} cm of alumina; no heat through the wall;"
            " lift: largest upward velocity over the lifting velocity, steps 1 to 6"]
    for name in CASES:
        for fine in (1, 2):
            s = stored(name, fine=fine)
            rows += [f"{name}, cells of {1000 * CELL / fine:.2f} mm: {CASES[name][1]:.2f} m, purge {CASES[name][2]:.0f} mol/m2, k {s['k']:.2f} 1/s:"
                     f" feed {s['feed']:.0f}, product {s['product']:.1f} mol/m2, N2 {100 * (1 - s['purity']):.2f} %, recovery {s['recovery']:.3f}",
                     f"  N2 working loading {s['work']:.3f} mol/kg, bed {s['coldest']:.0f} to {s['warmest']:.0f} C,"
                     f" N2 balance {100 * s['err']:.2f} %, last cycle {s['drift']:.1e} K; lift " + " ".join(f"{v:.2f}" for v in s["lift"])]
    save("s_cycles", rows)


def notes(cold, back):
    """Every other number of the model answer: other readings of the data, limits, and the filling step."""
    rows = []
    for name, o in OFFERS.items():
        shifted = solve(lambda T: T + bed(o, T)["dT"] / 2 - cold, cold - 20, cold)
        s, film = bed(o, shifted), neglected(o, cold)
        rows += [f"offer {name}: with {cold - 273.15:.1f} C at the END of adsorption: mean {shifted - 273.15:.1f} C, L with margins {s['safe']:.3f} m",
                 f"  cold part: 1/k with film x {film[0]:.3f}, with axial dispersion x {film[1]:.3f}; beta {film[2]:.2f} would give {film[3]:.3f} m",
                 f"  regeneration at 0.5 atm, same gas: {bed(o, cold, low=(LOW[0] / 2, LOW[1] / 2))['safe']:.3f} m"]
        longest = max(bed(o, T)["safe"] for T in (cold, 323.15))
        order = math.ceil(20 * longest) / 20
        rows.append(f"  largest length {longest:.3f} m; rounded up to 5 cm {order:.2f} m = {order * RHO:.0f} kg/m2")
        for room in (0.85,) if name == "A" else (0.75, 0.85):
            t = solve(lambda T: bed(o, T)["safe"] - room, 240.0, 298.15) - 273.15
            rows.append(f"  {room} m is enough down to a mean of {t:.1f} C (n_B/n_P constant: delta - delta_0 below {(25 - t) / back:.2f} K)")
        for p in (P_MID, 4.7, P_H):
            u_l = ergun(o, p, T_FEED)[3]
            rows.append(f"  at {p:.1f} atm the bed lifts at {u_l:.3f} m/s; 0.7 of it is {0.7 * u_l * p * ATM / R / T_FEED:.1f} mol/(m2 s)")
    if os.path.exists(STORE):
        import numpy as np
        for steps, text in ((SLOW, "slow"), (FAST, "fast")):
            for name in ("A4", "B3"):
                keep = np.load(STORE)
                m, r = cyclic(name, [keep[f"{name}_{j}"] for j in range(6)], cycles=2, steps=steps)
                fill = summary(m, r)["feed"] - FLUX * steps[2]
                rows.append(f"{text} steps, {name}: {fill:.0f} mol/m2 in {steps[1]:.0f} s of filling, at 4.7 atm"
                            f" {fill / steps[1] * R * T_FEED / 4.7 / ATM:.3f} m/s; lift " + " ".join(f"{v:.2f}" for v in r["lift"]))
    return rows


if __name__ == "__main__":
    main()
