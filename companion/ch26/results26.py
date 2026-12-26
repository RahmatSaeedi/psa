"""Chapter 26: prints every number of the chapter and writes the plot data.

    python companion/ch26/results26.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
import bookdata  # noqa: E402
from bookdata import ROOT, constant, publish  # noqa: E402
from ch05 import thermo5  # noqa: E402
from ch26 import filling26 as f  # noqa: E402
from ch26 import realgas26 as g  # noqa: E402
from ch26 import receiver26 as r  # noqa: E402
from design import demand, outdoor  # noqa: E402

PROG = "companion/ch26/results26.py"
BAR, R, VN = 1e5, g.R, g.VN


def write_output(program, name, lines):
    bookdata.write_output(program, name, [w for x in lines for w in textwrap.wrap(x, 76, subsequent_indent="    ")])


CHAPTER = "ch26_"


def k(name):
    return constant(CHAPTER + name)


D = {n: v["value"] for n, v in demand.records().items() if n.startswith("demand_design")}
PEAK, MEAN = D["demand_design_peak"], D["demand_design_average"]
SHORT = D["demand_design_short_peak"]
V, T = k("tank_volume"), k("tank_temperature")
PH, PON = k("tank_high") * BAR, k("tank_on") * BAR
ATM = outdoor.conditions("herat")["pressure_standard"] * 1000
PMIN = ATM + (k("line_pressure") + k("regulator_drop")) * BAR
NPL, PHI, TH = k("plant_flow"), k("product_fraction"), k("half_cycle")
VC, MC, CS = constant("cylinder_water_volume") / 1000, constant("cylinder_tare_mass"), k("cylinder_steel_heat")
T0, PF, PR = 293.15, k("fill_pressure") * BAR, k("residual_pressure") * BAR
PC, NB = k("changeover_pressure") * BAR, k("booster_flow")
HIN, HOUT = k("h_inside") * k("area_inside"), k("h_outside") * k("area_outside")
ETA, ES, TC = k("booster_efficiency"), k("stage_efficiency"), k("cooler_temperature")
TMAX = k("ringed_limit") + 273.15
PEAK_S, MEAN_S = r.mols(PEAK), r.mols(MEAN)
PS = PON


def table(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch26-{name}.csv")
    text = "\n".join([head] + [",".join(f"{v:.6g}" for v in x) for x in rows]) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def lesson_a():
    dp = r.ripple(PEAK_S, PHI, TH, V, T)
    sim = 0.0
    # base case of the simulator, per m2 of bed: tank 2 x 1.2 m, product 2.119 mol/(s m2)
    slope = R * 298.15 * 2.119 / 2.4
    nt = PH * V / (R * T)
    tau = nt / PEAK_S
    out = [f"demand peak {PEAK} mean {MEAN} Nm3/h = {PEAK_S:.4f}, {MEAN_S:.4f} mol/s; RT {R*T:.1f} J/mol",
           f"inflow while a bed delivers {PEAK_S/PHI:.4f} mol/s; no inflow for {(1-PHI)*TH:.2f} s",
           f"moles drawn in that time {PEAK_S*(1-PHI)*TH:.3f}; swing {dp/BAR:.4f} bar",
           f"step by step {r.simulate(PEAK_S, PHI, TH, V, T, PH)/BAR:.4f} bar",
           f"no tank but 0.5 m3 of pipe: {r.ripple(PEAK_S, PHI, TH, 0.5, T)/BAR:.3f} bar",
           f"V for 0.1 bar: {r.ripple(PEAK_S, PHI, TH, 1, T)/(0.1*BAR):.2f} m3",
           f"adiabatic gas: {1.4*dp/BAR:.4f} bar",
           f"simulator: falling slope RT n/V = {slope:.0f} Pa/s; formula with 20.4 s: "
           f"{slope*20.4/BAR:.3f}",
           f"  bar; simulator table: highest 5.895, lowest 5.495: 0.400 bar",
           f"gas in tank at 6 bar {nt:.1f} mol; exchange time {tau/60:.1f} min",
           f"product falls to 85 %: tank 93 -> 90 % after {tau*math.log(8/5)/60:.1f} min"]
    write_output(__file__, "a_receiver", out)
    rows = []
    for i in range(0, 1291):
        t = i * 0.1
        x = t % TH
        def p(vol):
            a = r.ripple(PEAK_S, PHI, TH, vol, T) / BAR
            return 5.8 + a * (x / (PHI * TH) if x < PHI * TH else (TH - x) / ((1 - PHI) * TH))
        rows.append((t, PEAK / PHI if x < PHI * TH else 0, PEAK, p(V), p(0.5)))
    table("receiver", "t,inflow,out,p3,p05", rows)


def lesson_b():
    band = PH - PON
    n = V * band / (R * T)
    out = [f"moles between start and stop {n:.2f}; plant {r.mols(NPL):.4f} mol/s"]
    for q in (10, 22.5, MEAN, PEAK, 40):
        a, b = r.on_off(r.mols(NPL), r.mols(q), V, band, T)
        out.append(f"demand {q:5.2f}: runs {a/60:6.2f} min, idle {b/60:5.2f} min, {3600/(a+b):.2f} starts/h")
    fm = r.starts_max(r.mols(NPL), V, band, T) * 3600
    out += [f"most starts {fm:.2f} per hour; V for {k('starts_allowed'):.0f}: {V*fm/k('starts_allowed'):.2f} m3",
            f"or band with 3 m3: {band/BAR*fm/k('starts_allowed'):.2f} bar"]
    write_output(__file__, "b_starts", out)
    V2 = V * fm / k("starts_allowed")
    table("starts", "q,v3,v6", [(q, *[3600 / sum(r.on_off(r.mols(NPL), r.mols(q), v, band, T)) if 0 < q < NPL
                                      else 0 for v in (V, V2)]) for q in [x * 0.45 for x in range(101)]])
    return fm, V2


def lesson_c(V2):
    out = [f"site pressure {ATM/BAR:.4f} bar; lowest tank pressure {PMIN/BAR:.4f} bar"]
    res = {}
    for name, p1, vol in (("full", PH, V), ("low", PON, V), ("full big", PH, V2), ("low big", PON, V2)):
        n = r.usable(vol, p1, PMIN, T)
        res[name] = n / PEAK_S / 60
        out.append(f"{name:9s} {n:7.2f} mol = {n*VN:.3f} Nm3: {n/PEAK_S/60:.2f} min at peak, "
                   f"{n/MEAN_S/60:.2f} at mean")
    dp = r.ripple(PEAK_S, PHI, TH, V, T)
    all_n = PH * V / (R * T)
    out += [f"vendor: 3 x 6 = 18 m3 / {PEAK} = {18/PEAK*60:.1f} min",
            f"tank holds {all_n:.1f} mol = {all_n*VN:.2f} Nm3; usable share {(PH-PMIN)/PH:.4f}, at start {(PON-PMIN)/PH:.4f}",
            f"unit check: RT/VN per bar: 1 m3 bar = {BAR/(R*T)*VN:.4f} Nm3",
            f"worst phase of the bed cycle takes {dp/BAR:.3f} bar = {dp*V/(R*T)/PEAK_S:.0f} s",
            f"until the alarm pressure (0.2 bar more): {r.usable(V, PH, PMIN-0.2*BAR, T)/PEAK_S/60:.2f} min"]
    n_short = r.mols(SHORT)
    out.append(f"short event {SHORT} Nm3/h: from 6.0 bar {r.usable(V, PH, PMIN, T)/n_short/60:.2f} min, "
               f"from 5.5 bar {r.usable(V, PON, PMIN, T)/n_short/60:.2f} min")
    low = PON - dp
    out.append(f"from 5.5 bar less the swing, {low/BAR:.4f} bar: isothermal {r.usable(V, low, PMIN, T)/PEAK_S:.0f} s, "
               f"adiabatic {r.adiabatic_time(V, low, PMIN, T, PEAK_S):.1f} s "
               f"({low*V/(R*T):.1f} mol, part {1-(PMIN/low)**(1/1.4):.4f})")
    out.append(f"start pressure for a start of 5 min: {r.start_pressure(V, PMIN, T, PEAK_S, 300)/BAR:.2f} bar")
    for hA in (0.0, 60.0, 1e4):
        t, Tg = r.discharge(V, PH, PMIN, T, hA, PEAK_S)
        out.append(f"discharge hA {hA:7.0f} W/K: {t/60:.2f} min, gas {Tg-T:.1f} K")
    out.append(f"adiabatic: 1-(P2/P1)^(1/1.4) = {1-(PMIN/PH)**(1/1.4):.4f} of the gas; isothermal {1-PMIN/PH:.4f}")
    for p in (6, 8, 10):
        for v in (3, 10):
            out.append(f"  tank {v:2d} m3 at {p:2d} bar: {r.usable(v, p*BAR, PMIN, T)/PEAK_S/60:5.1f} min")
    need = MEAN_S * 3600 * R * T / (PH - PMIN)
    out.append(f"tank for 1 h at mean demand: {need:.1f} m3")
    write_output(__file__, "c_usable", out)
    return res


def lesson_d():
    vp = r.pipe_volume([(200, 0.050), (400, 0.026), (800, 0.013)])
    n = r.usable(vp, 0.15 * BAR, 0, T)
    kap = 0.15 / PEAK
    nb = 10 * VC * g.density(PF, T0) + V * PH / (R * T0)
    out = ["pipe volumes " + " ".join(f"{r.pipe_volume([s]):.4f}" for s in ((200, .05), (400, .026), (800, .013))),
           f"pipeline {vp:.4f} m3; 0.15 bar = {n:.3f} mol = {n*VN:.3f} Nm3; {n/PEAK_S:.1f} s at peak",
           f"main regulator 4.10 - {kap:.5f} q: {4.1-kap*PEAK:.3f} at {PEAK}, {4.1-kap*MEAN:.3f} at {MEAN}, "
           f"{4.1-kap*SHORT:.3f} at {SHORT}",
           f"droop allowed for source 2 at 3.90: {0.1/PEAK:.4f} at the peak, {0.1/SHORT:.4f} at the short event; "
           f"same droop as source 1 gives {3.9-kap*PEAK:.2f} bar",
           f"back flow: ideal {r.equal_pressure(10*VC, 150, V, 6):.1f} bar; moles {nb:.0f}, "
           f"real {g.pressure(nb/(10*VC+V), T0)/BAR:.1f} bar",
           f"share of cylinder volume {10*VC/(10*VC+V):.4f}"]
    write_output(__file__, "d_layout", out)
    return n / PEAK_S


def lesson_e():
    out = ["virial constants " + " ".join(f"{x:.5g}" for x in g.K)]
    for t in (-15, 0, 20, 35, 50):
        K = 273.15 + t
        rho = g.density(PF, K)
        out.append(f"{t:4d} C: B {g.B(K)*1e6:7.2f} cm3/mol, C {g.C(K)*1e12:7.0f} cm6/mol2, rho {rho/1000:.4f}, Z {g.Z(rho, K):.4f}")
    rho = g.density(PF, T0)
    out += [f"20 C, 150 bar: B rho {g.B(T0)*rho:.4f}, C rho2 {g.C(T0)*rho**2:.4f}",
            f"NIST 6.5735 mol/L: Z = {150e5/(6573.5*R*T0):.4f}; ideal {150e5/(R*T0)/1000:.4f} mol/L",
            f"cylinder {VC*1000:.0f} L: {rho*VC:.1f} mol = {rho*VC*VN:.3f} Nm3, ideal {PF*VC/(R*T0):.1f} mol",
            f"at 10 bar {g.density(PR, T0)*VC:.2f} mol; at 14 bar {g.density(PC, T0)*VC:.2f} mol"]
    u10 = (rho - g.density(PR, T0)) * VC * VN
    u14 = (rho - g.density(PC, T0)) * VC * VN
    out += [f"usable to 10 bar {u10:.3f}, to 14 bar {u14:.3f} Nm3",
            f"with one Z = 0.936: {VC*(PF-PC)/(0.9362*R*T0)*VN:.3f}; ideal {VC*(PF-PC)/(R*T0)*VN:.3f}"]
    err = max(abs(g.Z(d['rho_mol_L'] * 1e3, d['T_K']) - d['P_bar'] * 1e5 / (d['rho_mol_L'] * 1e3 * R * d['T_K']))
              for d in g.DATA)
    out.append(f"largest error of Z in the fit {err:.4f} ({len(g.DATA)} points)")
    for t in (-15, 0, 15, 35, 50, 65):
        p = f.fill_pressure(PF, T0, 273.15 + t) / BAR
        out.append(f"closed cylinder at {t:3d} C: {p:.1f} bar; ideal {150*(273.15+t)/T0:.1f}")
    write_output(__file__, "e_real", out)
    table("z", "p,zm15,z20,z50", [(p, *[g.Z(g.density(p * BAR, 273.15 + t), 273.15 + t) for t in (-15, 20, 50)])
                                 for p in range(1, 221, 3)])
    table("z-nist", "p,z", [(d["P_bar"], d["P_bar"] * 1e5 / (d["rho_mol_L"] * 1e3 * R * d["T_K"])) for d in g.DATA
                           if abs(d["T_K"] - T0) < .01 and d["P_bar"] % 20 == 0])
    table("isochore", "t,p", [(t, f.fill_pressure(PF, T0, 273.15 + t) / BAR) for t in range(-15, 71, 5)])
    return u14


def lesson_f():
    a, b = g.density(PR, T0), g.density(PF, T0)
    q = f.heat_isothermal(VC, PR, PF, T0)
    ideal_n = PF * VC / (R * T0)
    out = [f"heat at constant T: ideal V dP {VC*(PF-PR)/1000:.0f} kJ, real {q/1000:.0f} kJ",
           f"u_res at 150 bar, 20 C: {g.u_res(b, T0):.0f} J/mol",
           f"Cv {g.CV:.3f}, gas {ideal_n:.1f} mol: {ideal_n*g.CV/1000:.2f} kJ/K; steel {MC*CS/1000:.2f} kJ/K",
           f"with steel, ideal: {f.with_wall(VC, PR, PF, T0, MC, CS):.1f} K; "
           f"real: {q/(b*VC*g.CV+MC*CS):.1f} K",
           f"ideal adiabatic, eq of Ch 7: {150/(10/T0+140/(1.4*T0))-273.15:.1f} C (gamma 1.4)"]
    for real in (False, True):
        e = f.fill(VC, PR, PF, T0, 1, MC, CS, 0, 0, real=real)[-1]
        s = f.settled(e[4], VC, T0) / BAR
        out.append(f"adiabatic {'real ' if real else 'ideal'}: {e[2]-273.15:.1f} C, {e[4]:.1f} mol, settles at {s:.1f} bar")
    out.append(f"time gas-wall {ideal_n*g.CV/HIN:.0f} s; wall-room {MC*CS/HOUT/60:.0f} min")
    curves = {}
    for m in (5, 20, 60, 120, 268):
        for hi in (0.5, 1, 2):
            x = f.fill(VC, PR, PF, T0, m, MC, CS, hi * HIN, HOUT)
            e = x[-1]
            out.append(f"{m:4d} min, h x {hi}: stops {e[0]/60:6.1f} min, gas {e[2]-273.15:5.1f} C, steel "
                       f"{e[3]-273.15:5.1f} C, settles {f.settled(e[4], VC, T0)/BAR:6.1f} bar, {e[4]/(b*VC):.3f}")
            if hi == 1:
                curves[m] = x
    for t in (35, 45, 55):
        out.append(f"stop pressure for 150 bar at 20 C, gas at {t} C: {f.fill_pressure(PF, T0, 273.15+t)/BAR:.1f} bar")
    write_output(__file__, "f_filling", out)
    for m, x in curves.items():
        step = max(1, len(x) // 80)
        table(f"fill{m}", "p,tg,tw", [(q[1] / BAR, q[2] - 273.15, q[3] - 273.15) for q in x[::step] + [x[-1]]])


def lesson_g(u14):
    rr = PF / PS
    a4 = 1 / 14
    out = [f"mean of four stages: a {a4:.4f}, factors {(PF/PS)**a4:.4f} {(PR/PS)**a4:.4f}, "
           f"bracket {f.mean_staged(TC, PS, PR, PF, 4)*a4/R/TC:.4f}, R T/a {R*TC/a4:.0f} J/mol",
           f"suction {PS/BAR} bar; ratio {rr:.3f}, ln {math.log(rr):.4f}",
           f"largest ratio of one stage for 170 C from 40 C: eta 1 {f.ratio_limit(TC, TMAX, 1):.3f}, "
           f"eta 0.8 {f.ratio_limit(TC, TMAX, ES):.3f}"]
    for e in (1, ES):
        out.append(f"  stages needed, eta {e}: {math.log(rr)/math.log(f.ratio_limit(TC, TMAX, e)):.2f}")
    for N in range(1, 6):
        x = rr ** (1 / N)
        out.append(f"N {N}: ratio {x:6.3f}, reversible {f.stage_out(TC, x, 1)-273.15:6.1f} C, eta 0.8 "
                   f"{f.stage_out(TC, x, ES)-273.15:6.1f} C, work {f.staged(TC, rr, N, 1)/1000:.2f} kJ/mol")
    mean = f.mean_staged(TC, PS, PR, PF, 4)
    kwh = lambda w: w / VN / 3.6e6            # noqa: E731
    ml = f.mean_log(PR / BAR, PF / BAR, PS / BAR)
    out += [f"isothermal: mean ln {ml:.4f}, last {math.log(rr):.4f}, ratio {ml/math.log(rr):.3f}",
            f"  mean work {R*TC*ml:.0f} J/mol = {kwh(R*TC*ml):.4f} kWh/Nm3",
            f"real gas at 40 C, final pressure: {g.vdp(PS, PF, TC):.0f} against {R*TC*math.log(rr):.0f} J/mol",
            f"4 stages, mean over the filling {mean:.0f} J/mol = {kwh(mean):.4f}; / {ETA} = {kwh(mean)/ETA:.3f} kWh/Nm3",
            f"  last cylinder pressure {kwh(f.staged(TC, rr, 4, 1))/ETA:.3f} kWh/Nm3"]
    N24 = MEAN * k("reserve_hours") / u14
    n = math.ceil(N24)
    fill_n = (g.density(PF, T0) - g.density(PC, T0)) * VC * VN
    out += [f"power of the booster {NB*kwh(mean)/ETA:.2f} kW mean, {NB*kwh(f.staged(TC, rr, 4, 1))/ETA:.2f} at the end",
            f"24 h at mean: {MEAN*24:.0f} Nm3 / {u14:.3f} = {N24:.1f} -> {n} cylinders",
            f"filling them: {n*fill_n:.0f} Nm3 / {NB:.0f} = {n*fill_n/NB:.1f} h; {n*fill_n*kwh(mean)/ETA:.0f} kWh",
            f"spare flow at mean {NPL-MEAN:.2f}, at peak {NPL-PEAK:.2f} Nm3/h",
            f"one bank of 10: {10*u14:.1f} Nm3 = {10*u14/MEAN:.2f} h at mean, {10*u14/PEAK:.2f} h at peak",
            f"time for a ramp of 10 at {NB:.0f}: {10*fill_n/NB:.2f} h"]
    write_output(__file__, "g_booster", out)
    table("work", "p,iso,stage4", [(p, kwh(R * TC * math.log(p * BAR / PS)), kwh(f.staged(TC, p * BAR / PS, 4, 1)) / ETA)
                                  for p in range(10, 151, 2)])
    return n, kwh(mean) / ETA


def lesson_h():
    out = []
    for ppm in (67, k("dry_oxygen")):
        for P in (1.01325, 6.0, 150.0):
            pw = ppm * 1e-6 * P * BAR
            tf = thermo5.frost_point(pw)
            td = thermo5.dew_point(pw)
            out.append(f"{ppm:4.0f} ppm, {P:7.2f} bar: p_w {pw:8.2f} Pa, frost {tf:6.1f} C, dew {td:6.1f} C")
    for t in (20, 0, -15):
        ps = thermo5.psat(t) if t >= 0 else thermo5.psat_ice(t)
        out.append(f"{t:4d} C: p_sat {ps:7.1f} Pa; most water at 150 bar {ps/PF*1e6:.1f} ppm")
    b = g.density(PF, T0) * VC
    out.append(f"67 ppm in a cylinder: {67e-6*b*1000:.2f} mmol = {67e-6*b*18.015*1000:.0f} mg")
    pw15 = thermo5.psat_ice(-15)
    P15 = f.fill_pressure(PF, T0, 258.15)
    out.append(f"  at -15 C the cylinder has {P15/BAR:.1f} bar: vapour holds {pw15/P15*1e6:.1f} ppm")
    x = 150 / 1.0
    out.append(f"trapped gas 1 -> 150 bar: gamma 1.4 {293.15*x**(0.4/1.4)-273.15:.0f} C; 10 -> 150: "
               f"{293.15*15**(0.4/1.4)-273.15:.0f} C")
    write_output(__file__, "h_hazard", out)
    rows = []
    for i in range(61):
        P = 1.01325 * (200 / 1.01325) ** (i / 60)
        def point(ppm):
            pw = ppm * 1e-6 * P * BAR
            return thermo5.dew_point(pw) if pw > 611 else thermo5.frost_point(pw)
        rows.append((P, point(67), point(10)))
    table("dew", "p,y67,y10", rows)


def examples():
    q, vol, p1, p2, tk = r.mols(12), 1.0, 8 * BAR, 5.5 * BAR, 308.15
    n = r.usable(vol, p1, p2, tk)
    out = [f"1: {q:.5f} mol/s; RT {R*tk:.1f}; swing {r.ripple(q, .5, 60, vol, tk)/BAR:.4f} bar; "
           f"usable {n:.2f} mol, {n/q/60:.2f} min; from 7.0 bar {r.usable(vol, 7*BAR, p2, tk)/q/60:.2f} min",
           f"   volume for 10 min: {600*q*R*tk/(p1-p2):.2f} m3; naive 8 m3 / 12 = {8/12*60:.0f} min"]
    tk = 318.15
    rho = g.density(PF, tk)
    out += [f"2: 40 L at 45 C, 150 bar: B {g.B(tk)*1e6:.2f}, C {g.C(tk)*1e12:.0f}, rho {rho:.1f}, Z {g.Z(rho, tk):.4f}, "
            f"n {rho*.04:.1f} mol; ideal rho {PF/(R*tk):.1f}",
            f"   first pass from ideal: Z {g.Z(PF/(R*tk), tk):.4f}",
            f"   at 20 C: Z {g.Z(rho, T0):.4f}, P {g.pressure(rho, T0)/BAR:.1f} bar; ideal {150*T0/tk:.1f}; "
            f"content against full {rho/g.density(PF, T0):.4f}"]
    ps, rr = 7 * BAR, 150 / 7
    u = (g.density(PF, T0) - g.density(PR, T0)) * VC * VN
    out += [f"3: ratio {rr:.2f}, stages {math.log(rr)/math.log(f.ratio_limit(TC, TMAX, ES)):.2f} (eta 0.8), "
            f"{math.log(rr)/math.log(f.ratio_limit(TC, TMAX, 1)):.2f} (eta 1)"]
    for N in (3, 4):
        out.append(f"   N {N}: {f.stage_out(TC, rr**(1/N), ES)-273.15:.0f} C at eta 0.8")
    mean4 = f.mean_staged(TC, ps, PR, PF, 4)
    e = mean4 / ETA / VN / 3.6e6
    out.append(f"   4 stages {e:.4f} kWh/Nm3; 20 cylinders {20*u:.1f} Nm3, {20*u*e:.1f} kWh, over 10 h "
               f"{2*u:.2f} Nm3/h and {2*u*e:.2f} kW")
    write_output(__file__, "m_examples", out)


def exercises():
    out = [f"1: {r.mols(20):.4f} mol/s, {r.mols(20)*15*R*T/2/BAR:.4f} bar",
           f"2: {r.usable(5, 7*BAR, 5.2*BAR, T0):.1f} mol, {r.usable(5, 7*BAR, 5.2*BAR, T0)/r.mols(25)/60:.1f} min",
           f"3: 4x(1-x) at 0.9 = {4*.9*.1:.2f}; {4*.09*r.starts_max(r.mols(NPL), V, PH-PON, T)*3600:.2f} per hour",
           f"4: {0.2/(0.15/PEAK):.1f} Nm3/h", f"5: {r.equal_pressure(.1, 150, 3, 6):.2f} bar"]
    r2 = (.1 * g.density(PF, T0) + 3 * g.density(6 * BAR, T0)) / 3.1
    p2 = g.pressure(r2, T0) / BAR
    out.append(f"5 real gas: {g.density(6*BAR, T0):.0f} mol/m3 in the tank, {r2:.0f} after, {p2:.2f} bar absolute, "
               f"{p2-ATM/BAR:.2f} gauge in Herat")
    rho, tk = g.density(PF, T0), 323.15
    out.append(f"6: rho {rho:.1f}: B rho {g.B(tk)*rho:.4f}, C rho2 {g.C(tk)*rho**2:.4f}, Z {g.Z(rho, tk):.4f}, "
               f"P {g.pressure(rho, tk)/BAR:.1f} bar, ideal {150*tk/T0:.1f}")
    n = .02 * PF / (R * T0)
    out.append(f"7: n {n:.1f} mol, {n*g.CV:.0f} + 13500 J/K, {f.with_wall(.02, PR, PF, T0, 15, 900):.1f} K")
    out.append(f"8: ln 75 = {math.log(75):.3f}, stages {math.log(75)/math.log(f.ratio_limit(TC, TMAX, ES)):.2f}; "
               f"fifth roots: {f.stage_out(TC, 75**.2, ES)-273.15:.0f} C")
    pi, tc = thermo5.psat_ice(-20), 253.15
    out.append(f"9: p_ice(-20) {pi:.1f} Pa, B {g.B(tc)*1e6:.2f}, C {g.C(tc)*1e12:.0f}, Z {g.Z(rho, tc):.4f}, {pi/PF*1e6:.1f} ppm; at the pressure of the cold cylinder "
               f"{f.fill_pressure(PF, T0, tc)/BAR:.1f} bar {pi/f.fill_pressure(PF, T0, tc)*1e6:.1f} ppm")
    for p1 in (PH, PON):
        out.append(f"10: 10 m3 from {p1/BAR:.1f} bar: {r.usable(10, p1, PMIN, T)/PEAK_S/60:.1f} min")
    write_output(__file__, "x_exercises", out)


def text_steps():
    """Steps that the text and the answers write out by hand."""
    rf, rc, rr = (g.density(p, T0) for p in (PF, PC, PR))
    fast = f.fill(VC, PR, PF, T0, 5, MC, CS, HIN, HOUT)[-1][4]
    part = fast / (rf * VC)
    u = (fast / VC - rc) * VC * VN
    tank = r.usable(1, PH, PMIN, T) * VN
    slow = f.fill(VC, PR, PF, T0, 268, MC, CS, HIN, HOUT)[-1][4] / (rf * VC)
    u_slow = (slow * rf - rc) * VC * VN
    n0 = PF * VC / (R * T0)
    out = [
        f"tank: {tank:.2f} Nm3 usable per m3; cylinder {(rf-rc)*VN:.0f}; usable part {(rf-rc)/rf:.3f}",
        f"cylinder filled in 5 min: content {part:.3f}, usable {u:.2f} Nm3, for 24 h {MEAN*24/u:.1f} cylinders",
        f"cylinder filled in 4.5 h: content {slow:.3f}, usable {u_slow:.2f} Nm3, for 24 h {MEAN*24/u_slow:.1f} cylinders",
        f"heat capacity: gas {n0*g.CV:.0f} (ideal n), steel {MC*CS:.0f} J/K; times {n0*g.CV/HIN:.0f} s, {MC*CS/HOUT:.0f} s",
        f"RT: {R*T:.1f} at 25 C, {R*T0:.1f} at 20 C, {R*TC:.1f} at {TC:.2f} K, {R*318.15:.1f} at 45 C, {R*308.15:.1f} at 35 C",
        f"ratio limit {f.ratio_limit(TC, TMAX, ES):.3f}, ln {math.log(f.ratio_limit(TC, TMAX, ES)):.4f}, T max {TMAX:.0f} K",
        f"least work {R*TC*f.mean_log(PR, PF, PS):.0f} J/mol = {R*TC*f.mean_log(PR, PF, PS)/VN/3.6e6:.4f} kWh/Nm3; "
        f"plant and booster {MEAN+NB:.1f} and {PEAK+NB:.1f} Nm3/h",
        f"density at 10 and 14 bar {rr:.0f}, {rc:.0f} mol/m3; 0 C against 35 C at 150 bar "
        f"{g.density(PF, 273.15)/g.density(PF, 308.15):.2f}",
        f"water in a full cylinder {rf*VC*67e-6:.4f} mol",
        f"answers: 1: {r.mols(20)*15:.2f} mol, {r.mols(20)*15*R*T/2:.0f} Pa; 2: {r.mols(25):.4f} mol/s, "
        f"{r.usable(5, 7e5, 5.2e5, T0)/r.mols(25):.0f} s; 8: ratio {75**.2:.2f}; "
        f"10: {r.starts_max(r.mols(NPL), 10, PH-PON, T)*3600:.1f} starts per hour",
    ]
    need, event = PEAK * bookdata.read("design", "plant_restart_time") / 60, bookdata.read("design", "plant_event_tank_gas")   # chapter 23
    backup, low = bookdata.read("design", "backup_volume"), bookdata.read("design", "product_pressure_min_herat")
    for name, x in (("restart, 15 min at the peak", need), ("short event of chapter 23", event)):
        out.append(f"{name}: {x:.2f} Nm3; tank " + ", ".join(
            f"{x/(r.usable(1, p, PMIN, T)*VN):.1f} m3 from {p/BAR:.1f} bar" for p in (PH, PON, 8e5)))
    full = (rf - rc) * VC * VN
    out.append(f"reserve of chapter 23: {backup:.0f} Nm3 / {full:.3f} = {backup/full:.1f} cylinders; refill "
               f"{backup/NB:.0f} h; project tank in Herat at least {low:.2f} bar, needed {PMIN/BAR:.2f}")
    write_output(__file__, "y_text", out)


def project():
    """Tank and manifold of the project: the relations of the chapter with the published inputs."""
    d = {n: bookdata.read("design", n) for n in (
        "oxygen_tank_volume", "oxygen_tank_start", "oxygen_tank_stop", "pipeline_set_pressure",
        "pipeline_regulator_drop", "product_pressure_min_herat", "site_herat_temperature_hot", "train_capacity",
        "backup_volume", "manifold_connected_time", "manifold_bank_size", "filling_booster_flow",
        "demand_emergency_average", "oxygen_tank_count", "oxygen_tank_bore", "oxygen_tank_wall_heat",
        "plant_restart_time", "plant_event_tank_gas", "first_tank_volume", "changeover_set_pressure",
        "demand_event_duration", "reserve_calls", "first_reserve_calls", "manifold_cylinders_connected",
        "manifold_cylinders_stored", "filling_booster_energy")}
    tk, vol, cap = d["site_herat_temperature_hot"] + 273.15, d["oxygen_tank_volume"], d["train_capacity"]
    lo, hi = d["oxygen_tank_start"] * BAR, d["oxygen_tank_stop"] * BAR
    need = ATM + (d["pipeline_set_pressure"] + d["pipeline_regulator_drop"]) * BAR
    n = r.usable(vol, lo, need, tk)
    t_re, t_ev = d["plant_restart_time"] * 60, d["demand_event_duration"] / 60
    event = (SHORT - cap) * t_ev
    tanks, bore, h_wall = int(d["oxygen_tank_count"]), d["oxygen_tank_bore"], d["oxygen_tank_wall_heat"]
    length, area = r.tank_shape(vol / tanks, bore)
    hA = h_wall * tanks * area
    cool = r.discharge(vol, lo, need, tk, hA, PEAK_S)[0]
    dry = r.adiabatic_time(vol, lo, need, tk, PEAK_S)
    restart, spare = PEAK * t_re / 3600, cap - MEAN
    ratio = hi / BAR / d["product_pressure_min_herat"]
    unit = (g.density(PF, T0) - g.density(PC, T0)) * VC * VN
    count = math.ceil(d["backup_volume"] / unit)
    bank = d["manifold_bank_size"] * unit
    out_mean = d["demand_emergency_average"]
    x = {"need": need / BAR, "gas": n * VN, "minutes": n / PEAK_S / 60,
         "event": (lo - event / VN * R * tk / vol) / BAR, "ratio": ratio,
         "hot": f.stage_out(tk, ratio, ES) - 273.15,
         "power": r.mols(cap) * f.staged(tk, ratio, 1, ETA) / 1000,
         "starts": r.starts_max(r.mols(cap), vol, hi - lo, tk) * 3600, "count": count,
         "banks": 2 * math.ceil(out_mean * d["manifold_connected_time"] / bank / 2),
         "refill": count * unit / min(cap - MEAN, d["filling_booster_flow"]),
         "cooling": cool / 60, "adiabatic": dry / 60, "length": length, "restart": restart,
         "volume": restart / (r.usable(1, lo, need, tk) * VN), "win_back": MEAN * t_re / 3600 / spare * 60,
         "one": n / tanks / PEAK_S / 60}
    options = []
    for v, k_ in ((d["first_tank_volume"], 1), (6.5, 2), (vol, tanks)):
        a_ = k_ * r.tank_shape(v / k_, bore)[1]
        options.append(f"  {v:.1f} m3 in {k_}: usable {r.usable(v, lo, need, tk)*VN:.2f} Nm3; one temperature "
                       f"{r.usable(v, lo, need, tk)/PEAK_S/60:.1f}, heat from the wall "
                       f"{r.discharge(v, lo, need, tk, h_wall*a_, PEAK_S)[0]/60:.1f}, no heat "
                       f"{r.adiabatic_time(v, lo, need, tk, PEAK_S)/60:.1f} min")
    dT = tk * PEAK_S * R / (hA + PEAK_S * R)          # steady cooling: n R T = hA (T_w - T)
    left = need * vol / (R * tk)
    more = left * dT / (tk - dT)
    out = [f"RT {R*tk:.0f} J/mol at {tk:.2f} K; tank must hold {need/BAR:.2f} bar; one train {r.mols(cap):.4f} mol/s",
           f"from {lo/BAR:.0f} bar: {n:.0f} mol = {n*VN:.2f} Nm3; {n/PEAK_S:.0f} s = {n/PEAK_S/60:.1f} min at the peak",
           f"event: {event:.2f} Nm3 = {event/VN:.0f} mol; tank falls {lo/BAR-x['event']:.2f} to {x['event']:.2f} bar",
           f"after the event {n - event/VN:.0f} mol are left: {(n - event/VN)/PEAK_S/60:.1f} min at the peak; "
           f"from {lo/BAR:.0f} bar without heat from the wall {r.adiabatic_time(vol, lo, need, tk, PEAK_S)/60:.1f} min",
           f"most starts {x['starts']:.2f} per hour ({x['starts']/3600:.2e} 1/s)",
           f"restart {t_re/60:.0f} min: {restart:.2f} Nm3; tank for it, gas kept warm, {x['volume']:.2f} m3",
           "minutes at the design peak from the start pressure:", *options,
           f"one vessel of {vol/tanks:.1f} m3: bore {bore:.1f} m, shell {length:.2f} m, over the heads {length+bore/2:.2f} m, "
           f"inside surface {area:.2f} m2; all vessels h A = {hA:.0f} W/K; one of {vol:.0f} m3: over the heads "
           f"{r.tank_shape(vol, bore)[0]+bore/2:.1f} m",
           f"hand check of the cooling: gas time scale {lo*vol/(R*tk)*2.5*R/hA/60:.1f} min; {dT:.1f} K colder; "
           f"{left:.0f} mol left if warm, {more:.0f} mol more if cold: {(n-more)/PEAK_S/60:.1f} min",
           f"one vessel alone, one temperature: {x['one']:.1f} min",
           f"win back: {MEAN*t_re/3600:.2f} Nm3 at the mean flow in {x['win_back']:.0f} min; {restart:.2f} Nm3 at the "
           f"peak with {cap-PEAK:.2f} Nm3/h spare in {restart/(cap-PEAK):.1f} h",
           f"grid cut during the short event: {SHORT*t_re/3600:.1f} Nm3 needed",
           f"calls of the cylinders per year: {d['reserve_calls']:.1f}, with the first tank {d['first_reserve_calls']:.0f}; "
           f"connected {d['manifold_cylinders_connected']:.0f}, in store {d['manifold_cylinders_stored']:.0f}",
           f"filling energy {d['filling_booster_energy']:.3f} kWh/Nm3 x {count*unit:.0f} Nm3 = "
           f"{d['filling_booster_energy']*count*unit:.0f} kWh",
           "the same per Nm3 from the changeover pressure 14 bar instead of 10: factor "
           f"{f.mean_staged(TC, lo, PC, PF, 4) / f.mean_staged(TC, lo, PR, PF, 4):.3f}",
           f"delivery booster: ratio {ratio:.2f}, r^(2/7) - 1 = {ratio**(2/7)-1:.3f}, outlet {x['hot']:.0f} C, "
           f"{x['power']:.2f} kW",
           f"cylinders {d['backup_volume']/unit:.1f} -> {count}; to 10 bar "
           f"{math.ceil(d['backup_volume']/((g.density(PF, T0)-g.density(PR, T0))*VC*VN))}",
           f"banks {out_mean*d['manifold_connected_time']/bank:.2f} -> {x['banks']}; one bank in the outbreak "
           f"{bank/out_mean:.2f} h",
           f"refill {count*unit:.0f} Nm3: one train {x['refill']:.0f} h, both trains "
           f"{count*unit/min(2*cap-MEAN, d['filling_booster_flow']):.0f} h; spare flow {cap-MEAN:.1f}, {2*cap-MEAN:.1f}; "
           f"both trains without the limit of the booster {count*unit/(2*cap-MEAN):.0f} h",
           f"booster stopped: line set pressure {d['product_pressure_min_herat']-ATM/BAR-d['pipeline_regulator_drop']:.2f} bar; "
           f"cylinders are set to {d['changeover_set_pressure']:.2f} bar"]
    write_output(__file__, "j_project", out)
    slope = lambda q: r.mols(q) * R * tk / vol / BAR * 60          # noqa: E731
    table("project", "t,none", [(t, lo / BAR - slope(PEAK) * t) for t in range(20)])
    table("project-event", "t,one", [(t, lo / BAR - slope(SHORT - cap) * t) for t in (0, 60 * t_ev)])
    table("project-cool", "t,p", [(0, lo / BAR)] + [
        (r.discharge(vol, lo, (lo - i * (lo - need) / 20), tk, hA, PEAK_S, dt=0.05)[0] / 60,
         (lo - i * (lo - need) / 20) / BAR) for i in range(1, 22)])
    marks = {"Need": need / BAR, "Warm": x["minutes"], "Cool": x["cooling"], "Restart": t_re / 60, "Event": x["event"]}
    decimals = {"Need": 2, "Event": 2, "Restart": 0}
    with open(os.path.join(ROOT, "diagrams", "data", "ch26-project-marks.tex"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("% written by companion/ch26/results26.py\n")
        for name, v in marks.items():
            fh.write(f"\\newcommand{{\\tank{name}}}{{{v:.{decimals.get(name, 1)}f}}}\n")
    return x


def main():
    project()
    text_steps()
    lesson_a()
    fm, V2 = lesson_b()
    res = lesson_c(V2)
    sec = lesson_d()
    u14 = lesson_e()
    lesson_f()
    n, e = lesson_g(u14)
    lesson_h()
    examples()
    exercises()

    def rec(value, unit, note):
        return {"value": value, "unit": unit, "note": note, "tag": "computed", "source": PROG, "retrieved": "2026-12-25"}
    publish("ch26", {
        "example_tank_minutes_full": rec(round(res["full"], 2), "min", "vendor's 3 m3 tank from 6.0 bar at the design peak"),
        "example_tank_minutes_worst": rec(round(res["low"], 2), "min", "the same from the pressure at which the plant starts"),
        "example_pipeline_seconds": rec(round(sec, 1), "s", "example pipeline, 0.15 bar (3.95 to 3.80), design peak"),
        "cylinder_usable_150_14": rec(round(u14, 3), "Nm3", "50 L cylinder, 150 to 14 bar absolute, 20 C, real gas"),
        "booster_energy": rec(round(e, 3), "kWh/Nm3", "mean over filling 10 to 150 bar from 5.5 bar, 4 stages, assumed efficiency"),
    })


if __name__ == "__main__":
    main()
