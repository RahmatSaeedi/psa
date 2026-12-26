"""Chapter 13: one adsorption bed, many cycles, with its energy balance.

Finite volumes along the bed (index 0 = feed end), several cases side by side. In every cell gas
and solid share one temperature; the loadings follow the extended Langmuir isotherm of chapter 9
through a linear driving force; the pressure is the same in the whole bed and follows a given program:
3 s equalisation (gas of a second bed enters at the product end), 3 s filling with feed, 24 s
adsorption, 3 s equalisation (gas leaves at the product end), 3 s blowdown, 24 s purge.
What enters at the product end has the mean temperature and composition of what left there.
The program does not use the cold-point formula of lesson c: it is the second route.

    python companion/ch13/swing_bed.py          # tables, from the stored steady states, a minute
    python companion/ch13/swing_bed.py --start  # makes the steady states from a uniform bed, hours
    python companion/ch13/swing_bed.py --slow   # only the steady state with slower filling, half an hour
"""
from __future__ import annotations

import os
import sys
import textwrap

import numpy as np
from scipy.linalg import solve_banded

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read  # noqa: E402

R = constant("gas_constant")
ATM = 101325.0
T_FEED = 296.15
QMAX = constant("lilsx_saturation")                                              # mol/kg
B0N, B0O = constant("lilsx_n2_b0") / 1e3, constant("lilsx_o2_b0") / 1e3          # 1/Pa
HN, HO = constant("lilsx_n2_heat"), constant("lilsx_o2_heat")
CG = 29.1                          # J/(mol K), gas and adsorbed molecules
CS_Z = 1000 * constant("lilsx_heat_capacity")
CS_A = constant("alumina_heat_capacity")
EPS = 0.60                         # gas space per bed volume, between and inside the pellets
RHO = 630.0                        # kg/m3, bed of zeolite
RHO_A = constant("alumina_bulk_density")
Y_FEED = constant("air_nitrogen")
P_HIGH, P_MID, P_LOW = 5.0 / Y_FEED * ATM, 3.7 * ATM, 1.0 * ATM
STEPS = (3.0, 3.0, 24.0, 3.0, 3.0, 24.0)                 # s
DT = (0.1, 0.1, 0.3, 0.1, 0.1, 0.3)
PATH = (P_LOW, P_MID, P_HIGH, P_HIGH, P_MID, P_LOW, P_LOW)   # pressure at the ends of the steps
FEED, PURGE = 17.0, 4.4            # mol/(m2 s), during adsorption and during purge
LAMBDA = 2.0                       # W/(m K): conduction 0.75 and the lag of the pellets 1.2
ROUNDS = 2
K_LDF = 2.0                        # 1/s
PELLET, COARSE = 0.45e-3, read("design", "bed_pellet_diameter")   # m: this bed, the project


def tridiagonal(diag, left, right, rhs):
    """Solve diag x_i - left x_(i-1) - right x_(i+1) = rhs for all cases at once."""
    m, n = rhs.shape
    ab = np.zeros((3, m * n))
    ab[1] = diag.ravel()
    ab[0, 1:] = -right.ravel()[:-1]
    ab[2, :-1] = -left.ravel()[1:]
    return solve_banded((1, 1), ab, rhs.ravel(), check_finite=False).reshape(m, n)


def lift_velocity(p, T, pellet):
    """Superficial velocity (m/s) at which upward gas carries the pellets: Ergun gradient = weight, chapter 6."""
    void, rho_p = constant("lilsx_bed_void"), constant("lilsx_pellet_density")
    gas = p * constant("molar_mass_dry_air") / R / T
    mu = constant("sutherland_beta") * T**1.5 / (T + constant("sutherland_temperature"))
    a = 150 * mu * (1 - void)**2 / void**3 / pellet**2
    b = 1.75 * gas * (1 - void) / void**3 / pellet
    return (-a + np.sqrt(a * a + 4 * b * (1 - void) * (rho_p - gas) * constant("standard_gravity"))) / (2 * b)


def run(layer, wall=0.0, length=1.2, cells=64, feed=FEED, purge=PURGE, cycles=4000, tol=1e-4,
        heat=(HN, HO), conduct=LAMBDA, state=None, split=1, steps=None, pellets=()):
    """layer: metres of alumina at the feed end (one value per case); wall: 4U/D in W/(m3 K).

    feed and purge are molar fluxes, mol/(m2 s); `length` is the length of the zeolite; `state` is
    the "state" of an earlier result; `split` divides every time step; `steps` gives other step times (s) with the
    same number of time steps. For every diameter (m) in `pellets`, lift[diameter][step] is the largest upward
    velocity in the zeolite over the lifting velocity, one value per case. Returns the last cycle: profiles, and at every face the
    moles, mean temperatures and conducted heat (`led`, divided by the heat capacity of the gas, mol K/m2)."""
    layer = np.atleast_1d(np.asarray(layer, float))
    m = len(layer)
    wall = np.broadcast_to(np.asarray(wall, float), (m,))[:, None]
    feed, purge = (np.broadcast_to(np.asarray(v, float), (m,)) for v in (feed, purge))
    dz = length / cells
    extra = np.round(layer / dz).astype(int)
    n = cells + extra.max()
    start = extra.max() - extra                       # first real cell of each case
    idx = np.arange(n)[None, :]
    real, zeo = idx >= start[:, None], np.broadcast_to(idx >= extra.max(), (m, n))
    act = np.where(zeo, 1.0, 0.0)
    rho = np.where(zeo, RHO, RHO_A)
    solid = np.where(zeo, RHO * CS_Z, RHO_A * CS_A)
    qn_heat, qo_heat = heat
    inner = idx[:, 1:] > start[:, None]               # faces between two real cells
    p, first = P_LOW, np.arange(m)

    def pull(T, p):
        return B0N * np.exp(HN / R / T) * p, B0O * np.exp(HO / R / T) * p

    if state is None:
        T, y = np.full((m, n), T_FEED), np.full((m, n), 0.3)
        bn, bo = pull(T, p)
        den = QMAX * act / (1 + bn * y + bo * (1 - y))
        qn, qo = den * bn * y, den * bo * (1 - y)
        t_prod, y_prod = np.full(m, T_FEED), np.full(m, 0.05)
    else:
        T, y, qn, qo, t_prod, y_prod = (np.array(v) for v in state)
    counts = [int(round(t / d)) * split for t, d in zip(STEPS, DT)]
    times = DT if steps is None else [d * new / t for d, new, t in zip(DT, steps, STEPS)]
    out = {"history": []}
    for c in range(cycles):
        T_start = T.copy()
        fwd, bwd, f_t, b_t, led, n2, vol_f, vol_b = (np.zeros((m, n + 1)) for _ in range(8))
        n2_out, old = np.zeros(m), EPS * p / R / T
        lift = {d: np.zeros((6, m)) for d in pellets}
        for s, count in enumerate(counts):
            dt, rise = times[s] / split, (PATH[s + 1] - PATH[s]) / counts[s]
            rate, g = K_LDF / (1 + K_LDF * dt), conduct * dt / dz**2
            side = np.where(inner, g, 0.0)
            c_left, c_right = np.pad(side, ((0, 0), (1, 0))), np.pad(side, ((0, 0), (0, 1)))
            for _ in range(count):
                p_new = p + rise
                y1, T1 = y, T
                for _ in range(ROUNDS):                                  # couple flow, y and T
                    bn, bo = pull(T1, p_new)
                    den = QMAX * act / (1 + bn * y1 + bo * (1 - y1))
                    dqn, dqo = rate * (den * bn * y1 - qn), rate * (den * bo * (1 - y1) - qo)
                    new = EPS * p_new / R / T1
                    sink = np.where(real, rho * (dqn + dqo) + (new - old) / dt, 0.0) * dz
                    N = np.zeros((m, n + 1))                             # molar flux at the faces
                    if s in (0, 2, 3):                                   # known at the feed end
                        N[:, 0] = feed if s == 2 else 0.0
                        N[:, 1:] = N[:, :1] - np.cumsum(sink, axis=1)
                    else:                                                # known at the product end
                        N[:, -1] = -purge if s == 5 else 0.0
                        N[:, :-1] = N[:, -1:] + np.cumsum(sink[:, ::-1], axis=1)[:, ::-1]
                    a, b = np.maximum(N, 0) * dt / dz, np.maximum(-N, 0) * dt / dz
                    left, right = a[:, :-1].copy(), b[:, 1:].copy()      # what flows in
                    into = np.where(real, left + right, 0.0)
                    gone = np.where(real, a[:, 1:] + b[:, :-1], 0.0)
                    ry, rt = np.zeros((m, n)), np.zeros((m, n))
                    ry[first, start] += left[first, start] * Y_FEED
                    rt[first, start] += left[first, start] * T_FEED
                    ry[:, -1] += right[:, -1] * y_prod
                    rt[:, -1] += right[:, -1] * t_prod
                    left[first, start], right[:, -1] = 0.0, 0.0
                    left[~real], right[~real] = 0.0, 0.0
                    # nitrogen, the uptake linear in the new y
                    up = dt * rho * rate
                    y1 = tridiagonal(new + gone + up * den * bn, left, right, old * y + ry + up * qn)
                    total = dqn + dqo                        # kept: the flows were built on it
                    dqn = rate * (den * bn * y1 - qn)
                    dqo = total - dqn
                    up_t, down_t = face_bend(T1, t_prod, start, inner)
                    # energy: in - out + conduction + heat of adsorption + pressure term - wall
                    cap = solid + CG * (old + rho * (qn + qo))
                    src = (dt * rho * (dqn * qn_heat + dqo * qo_heat) + EPS * (p_new - p)
                           + dt * wall * T_FEED - CG * np.diff(a * up_t - b * down_t, axis=1))
                    T1 = tridiagonal(cap + CG * into + c_left + c_right + dt * wall,
                                     CG * left + c_left, CG * right + c_right, cap * T + CG * rt + src)
                    y1, T1 = np.where(real, y1, Y_FEED), np.where(real, T1, T_FEED)
                qn, qo = qn + dt * dqn, qo + dt * dqo
                T, y, p, old = T1, y1, p_new, new                        # old: gas, mol/m3
                Tl = np.concatenate([np.full((m, 1), T_FEED), T], axis=1)
                yl = np.concatenate([np.full((m, 1), Y_FEED), y], axis=1)
                Tl[first, start], yl[first, start] = T_FEED, Y_FEED
                Tr = np.concatenate([T, t_prod[:, None]], axis=1)
                yr = np.concatenate([y, y_prod[:, None]], axis=1)
                for d in pellets:
                    up_flow = np.where(np.arange(n + 1) >= extra.max(), np.maximum(N, 0), 0.0) * R * Tl / p
                    lift[d][s] = np.maximum(lift[d][s], (up_flow / lift_velocity(p, Tl, d)).max(axis=1))
                n2_out += dz * a[:, -1] * yl[:, -1]
                fwd += a * dz
                bwd += b * dz
                f_t += a * dz * (Tl + up_t)
                b_t += b * dz * (Tr + down_t)
                led[:, 1:-1] += side * dz * (T[:, :-1] - T[:, 1:])
                n2 += dz * (a * yl - b * yr)
                vol_f += a * dz * R * Tl / p
                vol_b += b * dz * R * Tr / p
            if s in (2, 5):
                end = "hot" if s == 2 else "cold"
                out["T_" + end], out["q_" + end], out["o_" + end] = T.copy(), qn.copy(), qo.copy()
        t_prod, y_prod = f_t[:, -1] / fwd[:, -1], n2_out / fwd[:, -1]
        out["history"].append(np.abs(T - T_start).max(axis=1))
        if c > 2 and out["history"][-1].max() < tol:
            break
    tiny = 1e-12
    out.update(fwd=fwd, bwd=bwd, net=fwd - bwd, T_f=f_t / np.maximum(fwd, tiny),
               T_b=b_t / np.maximum(bwd, tiny), led=led / CG, n2=n2, vol_f=vol_f, vol_b=vol_b, start=start, lift=lift, t_product=t_prod,
               z=(np.arange(n) + 0.5 - extra.max()) * dz, face=(np.arange(n + 1) - extra.max()) * dz,
               state=(T, y, qn, qo, t_prod, y_prod))
    return out


def face_bend(T, t_prod, start, inner):
    """What a second-order scheme adds to the upwind temperature at every face, for gas going forward
    and for gas going back. Limited (van Leer), so that it makes no waves. Without it, coarse cells
    spread the thermal wave like a large extra conductivity."""
    m, n = T.shape
    full = np.concatenate([np.full((m, 1), T_FEED), T, t_prod[:, None]], axis=1)
    full[np.arange(n + 2)[None, :] <= start[:, None]] = T_FEED
    d = np.diff(full, axis=1)                                            # d[:, i]: step at face i
    here, behind, ahead = d[:, 1:-1], d[:, :-2], d[:, 2:]

    def half_mean(x, z):
        return np.where(inner & (x * z > 0), x * z / np.where(x + z == 0, 1.0, x + z), 0.0)

    up, down = np.zeros((m, n + 1)), np.zeros((m, n + 1))
    up[:, 1:-1], down[:, 1:-1] = half_mean(here, behind), -half_mean(here, ahead)
    return up, down


def performance(r, i):
    """Net product (mol/m2), its nitrogen fraction, recovery and residue of the N2 balance."""
    o, P, n2 = r["start"][i], r["net"][i, -1], r["n2"][i]
    return P, n2[-1] / P, (P - n2[-1]) / (r["fwd"][i, o] * (1 - Y_FEED)), (n2[o] - n2[-1]) / (r["fwd"][i, o] * Y_FEED)


CASES = {"none": (0.0, 0.0), "layer": (0.15, 0.0), "d100": (0.15, 20.0), "d20": (0.15, 100.0)}
FEED_ISO = 27.0                    # feed flux that gives the bed without heat nearly the same purity
STORE = os.path.join(HERE, "start.npz")


def steady(cells, cold=False, tol=1e-3):
    """The four cases and the bed without heat. The stored state is continued until it repeats itself."""
    old = {} if cold else np.load(STORE)
    get = lambda k: [old[f"{k}{cells}_{j}"] for j in range(6)] if old else None  # noqa: E731
    more = {"cycles": 20000 if cold else 60, "tol": 2e-5 if cold else tol, "cells": cells}
    r = run([v[0] for v in CASES.values()], [v[1] for v in CASES.values()], state=get("bed"), **more)
    iso = run([0.0], feed=FEED_ISO, heat=(0.0, 0.0), state=get("iso"), **more)
    return r, iso


def halved(cold=False, tol=1e-3):
    """The four cases with 64 cells and half the time step; `cold` starts from the stored full-step state."""
    old, name = np.load(STORE), "bed64" if cold else "half64"
    return run([v[0] for v in CASES.values()], [v[1] for v in CASES.values()], split=2,
               state=[old[f"{name}_{j}"] for j in range(6)], cycles=5000 if cold else 30, tol=2e-5 if cold else tol)


SLOW = (8.0, 10.0, 24.0, 8.0, 3.0, 31.0)     # s: step times that do not lift a bed of COARSE pellets


def slow(cold=False, tol=1e-3):
    """The first two cases with the times of SLOW and the same moles of feed and purge in the long steps."""
    old, name = np.load(STORE), "bed64" if cold else "slow64"
    return run([v[0] for v in list(CASES.values())[:2]], purge=PURGE * STEPS[5] / SLOW[5], steps=SLOW, pellets=(PELLET, COARSE),
               state=[old[f"{name}_{j}"][:2] for j in range(6)], cycles=5000 if cold else 3, tol=2e-5 if cold else tol)


def add_slow():
    r = slow(cold=True)
    keep = dict(np.load(STORE))
    keep.update({f"slow64_{j}": v for j, v in enumerate(r["state"])})
    np.savez_compressed(STORE, **keep)


def lifting(r):
    """Largest upward velocity over the lifting velocity: one line per case and pellet, steps 1 to 6."""
    return [f"  {k:5s} {1e3 * d:.2f} mm: " + " ".join(f"{v:5.2f}" for v in r["lift"][d][:, i])
            for i, k in enumerate(list(CASES)[:2]) for d in r["lift"]]


def lift_table():
    """Does the upward gas carry the pellets, and what do slower filling and equalisation change?"""
    old, C = np.load(STORE), lambda t: t - 273.15
    r = run([v[0] for v in list(CASES.values())[:2]], state=[old[f"bed64_{j}"][:2] for j in range(6)], cycles=1,
            pellets=(PELLET, COARSE))
    s = slow()
    rows = ["lifting velocity in m/s at 1, 3.7 and 6.4 atm, 23 C:"]
    rows += [f"  {1e3 * d:.2f} mm: " + ", ".join(f"{lift_velocity(p, T_FEED, d):.4f}" for p in (P_LOW, P_MID, P_HIGH))
             for d in (PELLET, COARSE)]
    fill = facts(r, 1)["feed"] - FEED * STEPS[2]
    rows += [f"feed in the 24 s step: {FEED * R * T_FEED / P_HIGH:.4f} m/s; layer: {fill:.0f} mol/m2 in 3 s of filling,"
             f" mean {fill / STEPS[1]:.0f} mol/(m2 s); at 3.7 atm {fill / STEPS[1] * R * T_FEED / P_MID:.3f} m/s",
             "largest upward velocity in the zeolite over the lifting velocity, by step:",
             f"steps {STEPS} s"] + lifting(r)
    rows += [f"steps {SLOW} s, same feed and purge in the long steps"] + lifting(s)
    rows += [f"largest change of T in the last cycle, slow steps: {s['history'][-1].max():.1e} K",
             "case   steps  feed product O2+Ar recov. coldest T_F 15cm waste product, C"]
    for i, k in enumerate(list(CASES)[:2]):
        for name, x in (("3 s", r), ("slow", s)):
            v = facts(x, i)
            rows.append(f"{k:6s} {name:5s} {v['feed']:5.0f} {v['product']:7.1f} {v['purity']:5.3f} {v['recovery']:6.3f}"
                        f" {C(v['t_cold']):7.1f} {C(v['t_f']):8.1f} {C(v['waste']):5.1f} {C(v['hot_product']):6.1f}")
    return rows


def make_start():
    keep = {}
    for cells in (64, 128):
        for k, r in zip(("bed", "iso"), steady(cells, cold=True)):
            keep.update({f"{k}{cells}_{j}": v for j, v in enumerate(r["state"])})
    np.savez_compressed(STORE, **keep)
    keep.update({f"half64_{j}": v for j, v in enumerate(halved(cold=True)["state"])})
    np.savez_compressed(STORE, **keep)


def facts(r, i):
    """Everything the text prints about one case."""
    o, zeo = r["start"][i], r["z"] > 0
    P, yn, rec, err = performance(r, i)
    d, ratio = r["T_f"][i] - r["T_b"][i], r["bwd"][i] / r["net"][i, -1]
    cold = r["T_cold"][i, o:].argmin() + o
    f = np.abs(r["face"] - 0.15).argmin()                                    # a face 15 cm inside the zeolite
    border = zeo.argmax()                                                    # face where the zeolite begins
    span = (r["q_hot"] - r["q_cold"])[i, zeo]
    return dict(feed=r["fwd"][i, o], back=r["bwd"][i, o], product=P, purity=1 - yn, recovery=rec, err=err,
                waste=r["T_b"][i, o], hot_product=r["t_product"][i], cold=cold, face=f, border=border,
                t_cold=r["T_cold"][i, cold], t_hot=r["T_hot"][i, cold], t_f=r["T_f"][i, f], d_f=d[f], ratio_f=ratio[f],
                d_0=T_FEED - r["T_b"][i, o], ratio_0=ratio[o], d_b=d[border], tf_b=r["T_f"][i, border],
                tb_b=r["T_b"][i, border], work=span.mean(), swing=(r["T_hot"][i, o:] - r["T_cold"][i, o:]).max(),
                loaded=(r["q_hot"] + r["o_hot"])[i, zeo].mean(), nloaded=r["q_hot"][i, zeo].mean(),
                v_f=r["vol_f"][i, o], v_b=r["vol_b"][i, o])


def main():
    from bookdata import ROOT, publish, write_output
    if "--start" in sys.argv:
        make_start()
    if "--start" in sys.argv or "--slow" in sys.argv:
        add_slow()
    C = lambda t: t - 273.15  # noqa: E731
    r, iso = steady(64)
    rows = [f"64 cells; steps {STEPS} s; feed {FEED} and purge {PURGE} mol/(m2 s); P {P_HIGH / ATM:.3f}, {P_MID / ATM} and"
            f" 1 atm; lambda {LAMBDA} W/(m K); rate {K_LDF} 1/s",
            f"largest change of T in the last cycle: {r['history'][-1].max():.1e} K"]
    csv = ["z," + ",".join(f"hot_{k},cold_{k},tf_{k},tb_{k}" for k in CASES)]
    for j in range(r["z"].size):
        line = [f"{100 * r['z'][j]:.2f}"]
        for i in range(len(CASES)):
            ok = j >= r["start"][i]
            line += [f"{C(v):.3f}" if ok else "nan" for v in
                     (r["T_hot"][i, j], r["T_cold"][i, j], r["T_f"][i, j + 1], r["T_b"][i, j + 1])]
        csv.append(",".join(line))
    with open(os.path.join(ROOT, "diagrams", "data", "ch13-profile.csv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(csv) + "\n")
    all_ = {k: facts(r, i) for i, k in enumerate(CASES)}
    for i, (k, v) in enumerate(all_.items()):
        law = v["hot_product"] - v["ratio_f"] * v["d_f"]
        full = law - r["led"][i, v["face"]] / v["product"]
        rows += [f"case {k}: layer {CASES[k][0]} m, 4U/D = {CASES[k][1]:.0f} W/(m3 K)",
                 f"  per cycle and m2: feed {v['feed']:.1f}, back {v['back']:.1f}, product {v['product']:.2f} mol",
                 f"  O2+Ar in product {v['purity']:.3f}, recovery {v['recovery']:.3f}, N2 balance error {100 * v['err']:.2f} % of feed",
                 f"  waste leaves at {C(v['waste']):.2f} C, product at {C(v['hot_product']):.2f} C",
                 f"  inlet: delta {v['d_0']:.3f} K, nB/nP {v['ratio_0']:.3f}",
                 f"  start of the zeolite: forward {C(v['tf_b']):.2f} C, back {C(v['tb_b']):.2f} C, delta {v['d_b']:.3f} K",
                 f"  forward gas {C(v['t_f']):.2f} C at z = {100 * r['face'][v['face']]:.1f} cm, delta {v['d_f']:.3f} K,"
                 f" nB/nP {v['ratio_f']:.3f}; law with product temperature {C(law):.2f} C,"
                 f" with conduction {C(full):.2f} C;"
                 f" from the inlet {C(T_FEED) - v['ratio_f'] * v['d_f'] + v['ratio_0'] * v['d_0']:.2f} C",
                 f"  coldest at end of regeneration {C(v['t_cold']):.2f} C at z = {100 * r['z'][v['cold']]:.1f} cm;"
                 f" there {C(v['t_hot']):.2f} C at end of adsorption; largest swing {v['swing']:.2f} K",
                 f"  N2 working loading of the zeolite {v['work']:.3f} mol/kg; loaded N2 {v['nloaded']:.2f}, N2+O2 {v['loaded']:.2f} mol/kg",
                 f"  actual volume through the feed end: feed {v['v_f']:.3f}, waste {v['v_b']:.3f} m3/m2; at one pressure:"
                 f" {v['feed'] * R * T_FEED / P_HIGH:.3f} at P_H, {v['back'] * R * v['waste'] / P_LOW:.3f} at P_L"]
    q = facts(iso, 0)
    rows += [f"bed of the first case with no heat of adsorption, feed {FEED_ISO} mol/(m2 s):",
             f"  feed {q['feed']:.0f}, product {q['product']:.1f} mol/m2 per cycle, O2+Ar {q['purity']:.3f},"
             f" recovery {q['recovery']:.3f}, N2 working loading {q['work']:.3f}"]
    write_output(__file__, "c_swing_bed", [w for v in rows for w in textwrap.wrap(
        v, 78, subsequent_indent="      ", drop_whitespace=False, break_on_hyphens=False)])

    fine, iso2 = steady(128)
    grid = ["same beds with 64 and with 128 cells",
            "case   O2+Ar         recovery      coldest, C     delta inlet, K product, C"]
    for i, k in enumerate(CASES):
        a, b = all_[k], facts(fine, i)
        grid.append(f"{k:6s} {a['purity']:.3f} {b['purity']:.3f}   {a['recovery']:.3f} {b['recovery']:.3f}  {C(a['t_cold']):6.1f}"
                    f" {C(b['t_cold']):6.1f}  {a['d_0']:6.2f} {b['d_0']:6.2f}  {C(a['hot_product']):6.1f} {C(b['hot_product']):6.1f}")
    b = facts(iso2, 0)
    grid.append(f"iso    {q['purity']:.3f} {b['purity']:.3f}   {q['recovery']:.3f} {b['recovery']:.3f}")
    half = halved()
    grid += ["64 cells, half the time step", "case   O2+Ar   recovery   coldest, C   product, C"]
    for i, k in enumerate(CASES):
        a = facts(half, i)
        grid.append(f"{k:6s} {a['purity']:.3f}   {a['recovery']:.3f}     {C(a['t_cold']):6.1f}      {C(a['hot_product']):6.1f}")
    write_output(__file__, "c_grid", grid)
    write_output(__file__, "c_lift", [w for v in lift_table() for w in textwrap.wrap(
        v, 78, subsequent_indent="      ", drop_whitespace=False, break_on_hyphens=False)])
    v = all_["layer"]
    rec = lambda x, u, n: {"value": round(float(x), 4), "unit": u, "note": n + " (teaching bed of ch 13)",  # noqa: E731
                           "tag": "computed", "source": "companion/ch13/swing_bed.py", "retrieved": "2026-12-25"}
    publish("ch13", {
        "bed_feed_per_cycle": rec(v["feed"], "mol/m2", "feed per cycle and cross-section"),
        "bed_bare_feed": rec(all_["none"]["feed"], "mol/m2", "feed per cycle, bed without guard layer"),
        "bed_back_per_cycle": rec(v["back"], "mol/m2", "waste per cycle and cross-section"),
        "bed_product_per_cycle": rec(v["product"], "mol/m2", "net product per cycle and cross-section"),
        "bed_feed_volume": rec(v["v_f"], "m3/m2", "actual volume of feed per cycle"),
        "bed_back_volume": rec(v["v_b"], "m3/m2", "actual volume of waste per cycle"),
        "bed_middle_temperature": rec(C(v["t_f"]), "C", "forward gas 15 cm inside the zeolite"),
        "bed_layer_delta": rec(v["d_b"], "K", "forward minus backward gas where the guard layer ends"),
        "bed_layer_forward": rec(v["tf_b"], "K", "forward gas where the guard layer ends"),
        "bed_working_nitrogen": rec(all_["none"]["work"], "mol/kg", "nitrogen taken up per cycle, bed without layer"),
        "bed_cold_temperature": rec(C(v["t_cold"]), "C", "coldest point, with guard layer")})


if __name__ == "__main__":
    main()
