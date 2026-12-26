"""Chapter 12: waves, shocks and the mass-transfer zone in a packed bed, by formula.

    python companion/ch12/bed_waves.py          # numbers, plot data, handover

The second route, a small finite-volume bed, is in companion/ch12/bed_cells.py.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE),) if p not in sys.path]
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402

def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


ATM = 101325.0
R = constant("gas_constant")
T0 = 296.15                                   # 23 C, as in chapter 9
EPS, RHO = constant("lilsx_bed_void"), constant("lilsx_bed_density")
QMAX = constant("lilsx_saturation")           # mol/kg
B_N = constant("lilsx_n2_b0") * 101.325 * math.exp(constant("lilsx_n2_heat") / R / T0)   # 1/atm
B_O = constant("lilsx_o2_b0") * 101.325 * math.exp(constant("lilsx_o2_heat") / R / T0)
Y_F = constant("air_nitrogen")                # the rest, O2 + Ar, is treated as O2
P = constant("cycle_n2_pressure_high") / Y_F  # atm, total
LENGTH, U = constant("sample_column_length"), constant("sample_column_velocity")
K = constant("test_column_ldf_rate")          # rounded from ldf_rate() below
Y_STOP = constant("sample_column_limit")
D_P = constant("sample_column_pellet")


def total_c(p=P, T=T0):
    """Molar concentration of the gas (mol/m3) at p atm."""
    return p * ATM / R / T


# [start: isotherm]
def loadings(y, p=P):
    """Equilibrium loadings (mol/kg) of N2 and O2 for N2 mole fraction y at p atm."""
    x, o = B_N * p * y, B_O * p * (1 - y)
    return QMAX * x / (1 + x + o), QMAX * o / (1 + x + o)
# [end: isotherm]


def slope(y, p=P):
    """d q_N* / d c_N (m3/kg) at N2 mole fraction y, total pressure constant."""
    a, d = 1 + B_O * p, (B_N - B_O) * p
    return QMAX * B_N * p * a / (a + d * y) ** 2 / total_c(p)


# [start: speeds]
def wave(u, dqdc, eps=EPS, rho=RHO):
    """Speed (m/s) of a small change of concentration; u is the superficial velocity."""
    return u / (eps + rho * dqdc)


def shock(u, dq, dc, eps=EPS, rho=RHO):
    """Speed (m/s) of a jump: dq (mol/kg) and dc (mol/m3) across it."""
    return u / (eps + rho * dq / dc)
# [end: speeds]


# [start: front]
def front_time(theta, k, r):
    """t - t_st (s) at which the loading at one place reaches theta = q/q_F."""
    return ((r * math.log(theta) - math.log(1 - theta)) / (1 - r) - 1) / k
# [end: front]


def front_theta(dt, k, r):
    """Inverse of front_time, by bisection."""
    a, b = -700.0, 40.0                       # logit of theta
    f = lambda s: 1 / (1 + math.exp(-s))      # noqa: E731
    for _ in range(200):
        m = (a + b) / 2
        # ln(theta) and ln(1-theta) written so that neither end loses digits
        lt, l1 = -math.log1p(math.exp(-m)), -math.log1p(math.exp(m)) if m < 30 else -m
        val = ((r * lt - l1) / (1 - r) - 1) / k
        a, b = (m, b) if val < dt else (a, m)
    return f(a)


def to_gas(theta, s):
    """X = y/y_F that belongs to theta in a constant-pattern front."""
    return theta / (s + (1 - s) * theta)


def to_solid(x, s):
    return s * x / (1 - (1 - s) * x)


class Front:
    """N2 front that enters a clean bed full of O2 at constant pressure and temperature."""

    def __init__(self, u=U, y_f=Y_F, p=P, k=K, length=LENGTH, eps=EPS, rho=RHO):
        self.c, self.k, self.length = total_c(p), k, length
        self.qn, self.qo = loadings(y_f, p)
        self.qo0 = loadings(0.0, p)[1]
        self.w = shock(u, self.qn, self.c * y_f, eps, rho)
        self.t_st = length / self.w
        # total balance over the front: outlet velocity
        self.u_p = u - self.w * rho * (self.qn + self.qo - self.qo0) / self.c
        a = 1 + B_O * p
        self.r = a / (a + (B_N - B_O) * p * y_f)          # curvature of the isotherm
        self.s = (self.u_p - self.w * eps) / (u - self.w * eps)   # change of velocity
        self.y_f, self.u = y_f, u

    def y_out(self, t):
        return self.y_f * to_gas(front_theta(t - self.t_st, self.k, self.r * self.s), self.s)

    def t_break(self, y=Y_STOP):
        th = to_solid(y / self.y_f, self.s)
        return self.t_st + front_time(th, self.k, self.r * self.s)

    def zone(self, a=0.05):
        """Length (m) between loadings a and 1 - a of q_F."""
        r = self.r * self.s
        return self.w / self.k * (1 + r) / (1 - r) * math.log((1 - a) / a)


D_M1 = constant("diffusion_n2_o2_a") * T0 ** constant("diffusion_n2_o2_s") * 1e-4   # m2/s at 1 atm


def pore_diffusivity(p=P):
    """D_e (m2/s) of chapter 11 at total pressure p: its two published values give the two
    unknowns of 1/D_e = (tau/eps_p) (p/D_m1 + 1/D_K), a straight line in p."""
    lo = 1 / read("ch11", "effective_pore_diffusivity_1atm")
    hi = 1 / read("ch11", "effective_pore_diffusivity_feed")
    return 1 / (lo + (hi - lo) * (p - 1) / (P - 1))


def knudsen():
    """D_K (m2/s) that belongs to those two values: what is left of 1/D_e at p = 0."""
    return constant("lilsx_tortuosity") / constant("lilsx_pellet_void") * pore_diffusivity(0.0)


def storage(p=P, y=Y_F):
    """Lambda = eps_p + rho_p q_F/c_F for a pellet that goes from no N2 to the feed."""
    return constant("lilsx_pellet_void") + constant("lilsx_pellet_density") * loadings(y, p)[0] / total_c(p) / y


# [start: rate]
def ldf_rate(d_p=D_P, p=P, u=U):
    """k (1/s) with and without the boundary layer, and k_f (m/s): relation of chapter 11."""
    rho = total_c(p) * constant("molar_mass_dry_air")
    mu = constant("air_viscosity_sutherland_beta") * T0**1.5 / (T0 + constant("air_viscosity_sutherland_s"))
    d_m = D_M1 / p
    re, sc = rho * u * d_p / mu, mu / rho / d_m
    k_f = (2 + 1.1 * sc ** (1 / 3) * re**0.6) * d_m / d_p
    pore, film = storage(p) * d_p**2 / 60 / pore_diffusivity(p), storage(p) * d_p / 6 / k_f
    return 1 / (pore + film), 1 / pore, k_f, re, sc
# [end: rate]


def dispersion(u=U, d_p=D_P, p=P):
    """Axial dispersion coefficient (m2/s), relation of chapter 11."""
    return (0.45 + 0.55 * EPS) * D_M1 / p + u / EPS * d_p / 2


def mean_by_hand(f, t):
    """Mean N2 of the gas collected up to t (flow-weighted), small term w eps y_N left out."""
    rs = f.r * f.s
    x = front_theta(t - f.t_st, f.k, rs)
    area = (-math.log(1 - x) / (1 - rs) - x) / f.k
    return x, area, (f.u - f.w * EPS) * f.y_f * area / (f.u_p * t)


def table(name, header, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.5g}" for v in row] for row in rows])


def main():
    import bed_cells as column                                      # the numerical bed, same folder

    f = Front()
    c, cn = f.c, f.c * Y_F
    v = U / EPS
    save("a_balance", [
        f"total pressure {P:.3f} atm; b_N {B_N:.4f}, b_O {B_O:.4f} 1/atm; c = {c:.1f}, c_N = {cn:.1f} mol/m3",
        f"q_N {f.qn:.3f}, q_O {f.qo:.4f} mol/kg behind the front; pure O2 {f.qo0:.3f} mol/kg",
        f"N2 in 1 m3 of bed: gas {EPS * cn:.1f} mol, zeolite {RHO * f.qn:.0f} mol, ratio {RHO * f.qn / EPS / cn:.1f}",
        f"velocity in the voids {v:.3f} m/s, gas alone crosses the bed in {LENGTH / v:.2f} s",
        f"gas inside the pellets, left out: (1-eps_b) eps_p c_F = {(1 - EPS) * constant('lilsx_pellet_void') * cn:.1f} mol"
        f" per m3 of bed; t_st would grow by {(1 - EPS) * constant('lilsx_pellet_void') / U:.2f} s",
        f"N2 fed per m2 and second: {U * cn:.2f} mol",
        f"at 5 atm and 0.79 atm of N2 (1 atm of air): c = {total_c(1):.2f} mol/m3",
    ])
    s0, sf = slope(0.0), slope(Y_F)
    w0, wf = wave(U, s0), wave(U, sf)
    save("b_wave", [
        f"slope of the isotherm at zero N2: {s0:.5f} m3/kg; rho_b slope / eps = {RHO * s0 / EPS:.1f}",
        f"share of time in the gas {1 / (1 + RHO * s0 / EPS):.4f}",
        f"trace of N2 in O2: speed {w0 * 1000:.2f} mm/s, crosses 1 m in {LENGTH / w0:.1f} s",
        f"slope at feed concentration: {sf:.6f} m3/kg; ratio {RHO * sf / EPS:.2f};"
        f" speed {wf * 1000:.1f} mm/s, 1 m in {LENGTH / wf:.1f} s",
        *[f"  p_N = {pn:4.2f} atm: slope {slope(pn / P):.5f} speed {1000 * wave(U, slope(pn / P)):6.2f} mm/s"
          f"  time {LENGTH / wave(U, slope(pn / P)):6.1f} s" for pn in (0, .5, 1, 2, 3, 4, 5)],
        f"O2 trace in O2: slope {QMAX * B_O * P / (1 + B_O * P) / c:.5f}",
    ])
    save("c_shock", [
        f"chord q_F/c_F = {f.qn / cn:.5f} m3/kg; rho_b x = {RHO * f.qn / cn:.3f}",
        f"shock speed {f.w * 1000:.2f} mm/s; 1 m in t_st = {f.t_st:.2f} s",
        f"by the whole bed: N2 held {EPS * cn + RHO * f.qn:.0f} mol/m2, fed {U * cn:.2f} mol/(m2 s)"
        f" -> {(EPS * cn + RHO * f.qn) / (U * cn):.2f} s",
        f"void term left out: {RHO * f.qn / U / cn:.2f} s ({100 * EPS * cn / (EPS * cn + RHO * f.qn):.1f} % of the N2 is gas)",
        f"order: {w0 * 1000:.1f} < {f.w * 1000:.1f} < {wf * 1000:.1f} mm/s",
        f"geometric mean of the end speeds {1000 * math.sqrt(w0 * wf):.1f} mm/s",
        f"argon trace in O2 (as O2): speed {1000 * wave(U, f.qo0 / c):.0f} mm/s, {wave(U, f.qo0 / c) / w0:.1f} times N2",
        f"chord = geometric mean of end slopes: sqrt = {math.sqrt(s0 * sf):.5f}",
    ])
    # d: regeneration
    sweep = column.run(Front(k=4.0), bulk=True, purge=True, t_end=125, cells=120)
    low = [(p, slope(0.0, p), total_c(p), total_c(p) * (EPS + RHO * slope(0.0, p))) for p in (P, 1.0)]
    save("d_regeneration", [
        f"at {P:.2f} atm and {U} m/s of pure O2: first change {LENGTH / wf:.1f} s, last N2 {LENGTH / w0:.1f} s",
        f"ratio of last time to loading time {LENGTH / w0 / f.t_st:.2f}; 1/r = {1 / f.r:.2f}",
        *[f"p = {p:.2f} atm: slope {s:.4f} m3/kg, volume of gas {EPS + RHO * s:.1f} m3 per m3 of bed, {n:.0f} mol/m3"
          for p, s, _, n in low],
        f"ratio of moles {low[0][3] / low[1][3]:.2f}",
        f"r at 1 atm (N2 up to 0.8 atm): {(1 + B_O) / (1 + B_O + (B_N - B_O) * .8):.3f}; r at {P:.2f}: {f.r:.3f}",
        f"at 1 atm, 0.2 m/s: last N2 {LENGTH / wave(U, slope(0, 1.0)):.0f} s",
        "bed in equilibrium with air, swept with O2; numerical, changing velocity, k = 4 1/s:",
        *[f"  outlet p_N {P * y:.2f} atm (y {y}): formula {LENGTH / wave(U, slope(y)):6.1f} s, numerical"
          f" {float(sweep.t[(sweep.y <= y).argmax()]):6.1f} s" for y in (.7, .4, .2, .05, .01)],
    ])
    # e: much nitrogen
    save("e_bulk", [
        f"adsorbed behind {f.qn + f.qo:.4f}, ahead {f.qo0:.4f}, difference {f.qn + f.qo - f.qo0:.4f} mol/kg",
        f"outlet velocity {f.u_p:.4f} m/s = {f.u_p / U:.3f} of the inlet",
        f"if O2 were not adsorbed: {U * (1 - Y_F) + f.w * EPS * Y_F:.4f} m/s",
        f"O2 fed {U * (1 - Y_F) * c:.2f}, O2 out {f.u_p * c:.2f} mol/(m2 s): ratio {f.u_p / U / (1 - Y_F):.2f}",
        f"  from the voids {f.w * EPS * c * Y_F:.2f}, from the zeolite {f.w * RHO * (f.qo0 - f.qo):.2f}",
        f"O2 in the bed at the start {EPS * c + RHO * f.qo0:.0f} mol/m2, at the end {EPS * c * (1 - Y_F) + RHO * f.qo:.0f}",
        f"O2 out over t_st {f.u_p * c * f.t_st:.0f} mol/m2, fed {U * (1 - Y_F) * c * f.t_st:.0f}",
        f"velocity ratio seen from the front s = {f.s:.3f} ({f.u_p - f.w * EPS:.4f} / {U - f.w * EPS:.4f})",
    ])
    # f, g: the zone
    lag = sum((to_gas(x, f.s) - x) * (front_time(x + 5e-4, K, f.r * f.s) - front_time(x - 5e-4, K, f.r * f.s))
                      for x in (i / 1000 + 5e-4 for i in range(1, 999)))
    rr = f.r * f.s
    sim = column.run(f, bulk=True)
    dil = column.run(f, bulk=False)
    d_ax = dispersion()
    k_d = f.w * (v - f.w) / d_ax
    k_all = 1 / (1 / K + 1 / k_d)
    save("f_zone", [
        f"r = {f.r:.4f}; s = {f.s:.4f}; r s = {rr:.4f}; w/k = {f.w / K * 1000:.1f} mm",
        "constant velocity (r):",
        f"  zone 5 to 95 %: {math.log(19) * (1 + f.r) / (1 - f.r) / K:.2f} s = {f.w * math.log(19) * (1 + f.r) / (1 - f.r) / K:.3f} m",
        *[f"  loading {th:4.2f}: t - t_st = {front_time(th, K, f.r):6.2f} s" for th in (.01, .05, .5, .95, .99)],
        "real case (r s):",
        f"  zone 5 to 95 %: {f.zone() / f.w:.2f} s = {f.zone():.3f} m",
        *[f"  loading {th:4.2f} (y_N {Y_F * to_gas(th, f.s):.3f}): t - t_st = {front_time(th, K, rr):6.2f} s"
          for th in (.01, .05, .5, .95, .99)],
        f"numerical bed, constant velocity: t(y=1%) {dil.time_of(Y_STOP):.2f} s against"
        f" {f.t_st + front_time(Y_STOP / Y_F, K, f.r):.2f} s",
        f"numerical bed, real case: t(y=1%) {sim.time_of(Y_STOP):.2f} s against {f.t_break():.2f} s",
        f"  t(y=10%) {sim.time_of(.1):.2f} against {f.t_break(.1):.2f};  t(y=50%) {sim.time_of(.5):.2f} against {f.t_break(.5):.2f}",
        f"  centre of all N2 before the centre of the loading by {lag * EPS * cn / (EPS * cn + RHO * f.qn):.3f} s",
        *[f"  O2 {ko:g} times as fast as N2: numerical t(y=1%) {column.run(f, ko=ko).time_of(Y_STOP):.2f} s" for ko in (.5, 2)],
        *[f"  bed of {L} m: numerical {column.run(Front(length=L), cells=200).time_of(Y_STOP):.2f} s, formula {Front(length=L).t_break():.2f} s"
          for L in (.1, .182, .25, .5)],
        f"  mass closure of N2: {sim.closure:.2e}; outlet velocity before breakthrough {sim.u_early:.4f} m/s",
    ])
    rows = []
    for name, u, L, kk in (("test column", U, LENGTH, K), ("length doubled", U, 2 * LENGTH, K),
                           ("velocity halved", U / 2, LENGTH, K), ("pellet halved", U, LENGTH, 4 * K),
                           ("k halved", U, LENGTH, K / 2)):
        g = Front(u=u, k=kk, length=L)
        rows.append(f"  {name:17s} w {g.w * 1000:5.1f} mm/s  zone {g.zone():.3f} m  t_st {g.t_st:5.2f} s  t_b {g.t_break():5.2f} s"
                    f"  lost {100 * (1 - g.t_break() / g.t_st):4.1f} %")
    with_d = column.run(f, bulk=True, d_ax=d_ax)
    g = Front(k=k_all)
    save("g_length", [
        f"D_m {D_M1 / P:.3e}, D_K {knudsen():.3e}, D_e {pore_diffusivity():.3e} m2/s; Lambda {storage():.3f}",
        *[f"k for {d * 1000:.2f} mm: {ldf_rate(d)[0]:.3f} 1/s, pores alone {ldf_rate(d)[1]:.3f}; Re {ldf_rate(d)[3]:.1f}"
          f" Sc {ldf_rate(d)[4]:.3f} k_f {ldf_rate(d)[2]:.4f} m/s" for d in (D_P, D_P / 2, .00045)],
        f"at 1.5 atm: D_e {pore_diffusivity(1.5):.3e}, Lambda {storage(1.5):.1f}; k of {D_P * 1000:.1f} mm"
        f" {ldf_rate(D_P, 1.5, .1)[0]:.3f}, of 0.67 mm {ldf_rate(.00067, 1.5, .1)[0]:.2f} 1/s",
        *rows,
        f"D_ax = {d_ax:.3e} m2/s (molecular part {(0.45 + 0.55 * EPS) * D_M1 / P:.1e}); k_D = w (v - w)/D_ax = {k_d:.1f} 1/s; together {k_all:.3f} 1/s",
        f"  t(y=1%) with dispersion: formula {g.t_break():.2f}, numerical {with_d.time_of(Y_STOP):.2f} s;"
        f" without {f.t_break():.2f}",
        f"  zone with dispersion {g.zone():.3f} m against {f.zone():.3f}",
        f"molecular diffusion at {P:.1f} atm over the bed, L^2/D: {LENGTH**2 / (D_M1 / P) / 86400:.1f} days",
    ])
    # h: breakthrough
    t_b = f.t_break()
    lub = f.w * (f.t_st - t_b)
    ch9 = read("ch09", "working_capacity_n2_with_heat")
    save("h_breakthrough", [
        f"t_st {f.t_st:.2f} s; t_b (y_N = {Y_STOP:g}) {t_b:.2f} s; difference {f.t_st - t_b:.2f} s",
        f"  theta there {to_solid(Y_STOP / Y_F, f.s):.5f}, X = {Y_STOP / Y_F:.5f}",
        f"outlet N2 at 30 s: {f.y_out(30.0):.3f} (numerical {sim.y_at(30.0):.3f}); at 29 s {f.y_out(29.0):.3f}; at 28 s {f.y_out(28.0):.4f}",
        *[f"  k = {kk}: t_b {Front(k=kk).t_break():.2f}, y at 30 s {Front(k=kk).y_out(30.0):.3f}" for kk in (.35, .5, 1.4, 2.8)],
        f"length of unused bed {lub:.3f} m; used share {100 * t_b / f.t_st:.1f} %;"
        f" usable loading {f.qn * t_b / f.t_st:.2f} of {f.qn:.2f} mol/kg",
        "length  t_st   t_b   share unused",
        *[f"{L:5.2f} {g.t_st:6.2f} {g.t_break():6.2f} {100 * (1 - g.t_break() / g.t_st):6.1f} %"
          for L, g in ((L, Front(length=L)) for L in (.1, .25, .5, 1, 2))],
        f"bed for 30 s: {f.w * 30 + lub:.3f} m; 10 s: {f.w * 10 + lub:.3f}; 3 s: {f.w * 3 + lub:.3f}; 0.3 s: {f.w * .3 + lub:.3f} m;"
        f" without zone {f.w * 30:.3f} {f.w * 10:.3f} {f.w * 3:.3f} {f.w * .3:.4f}",
        f"zeolite per m2: {RHO * (f.w * 30 + lub):.0f} kg; 0.3 s {RHO * (f.w * .3 + lub):.0f} kg, without zone {RHO * f.w * .3:.1f}",
        f"regenerated bed, working capacity {ch9}: speed {shock(U, ch9, cn) * 1000:.1f} mm/s, t_st {LENGTH / shock(U, ch9, cn):.1f} s",
        f"O2 out up to t_b {f.u_p * c * t_b:.0f} mol/m2 at {f.u_p * c:.2f} mol/(m2 s)",
        f"mean N2 of all gas out until 30 s: {sim.mean_y(30.0):.4f}; until t_b {sim.mean_y(t_b):.5f}",
        f"outlet N2 at 31, 32 s: {f.y_out(31):.3f}, {f.y_out(32):.3f}; mean until then {sim.mean_y(31):.4f}, {sim.mean_y(32):.4f}",
        *[f"mean until {t} s by hand: xi {h[0]:.3f}, area {h[1]:.4f} s, mean {h[2]:.4f}"
          for t, h in ((t, mean_by_hand(f, t)) for t in (30, 31, 32))],
        f"velocity 5 % higher: t_st {Front(u=1.05 * U).t_st:.2f}, t_b {Front(u=1.05 * U).t_break():.2f} s, y at 28 s"
        f" {Front(u=1.05 * U).y_out(28.0):.3f}",
        f"closed at 26 s: y {f.y_out(26.0):.5f}; with 5 % more flow {Front(u=1.05 * U).y_out(26.0):.5f};"
        f" with k halved {Front(k=K / 2).y_out(26.0):.3f}",
        f"area of 1 - c_out/c_F: {(sim.q_from_curve(False) * RHO + EPS * cn) * LENGTH / U / cn:.2f} s",
        f"loading from the area of the curve: with the flow out {sim.q_from_curve(True):.3f}, with y only"
        f" {sim.q_from_curve(False):.3f}, true {f.qn:.3f} mol/kg",
    ])
    # worked examples
    a1 = Front(u=.1, y_f=Y_F, p=1.5, k=4.0, length=.5)
    # laboratory tube with measured curve, constant velocity
    q_lab = (.1 * 2.0 * 610 - .4 * .30 * 2.0) / (650 * .30)
    w_lab = .30 / 610
    save("m_examples", [
        "1. tube 0.30 m, u = 0.10 m/s, c_F = 2.0 mol/m3, eps 0.40, rho_b 650: t(1%) = 540 s, t_st = 610 s",
        f"   fed {.1 * 2 * 610:.1f} mol/m2; gas {.4 * .3 * 2:.2f}; q_F = {q_lab:.3f} mol/kg; w = {w_lab * 1000:.3f} mm/s;"
        f" LUB = {w_lab * 70:.4f} m; share {100 * 540 / 610:.1f} %",
        f"   bed 1.5 m: t_st {1.5 / w_lab:.0f} s, t_b {(1.5 - w_lab * 70) / w_lab:.0f} s, used {100 * (1.5 - w_lab * 70) / 1.5:.1f} %"
        f"; proportional rule gives {540 * 5} s",
        "2. low pressure column: 1.5 atm air, u = 0.1 m/s, k = 4 1/s, L = 0.5 m",
        f"   q_N {a1.qn:.4f}, q_O {a1.qo:.4f}, q_O0 {a1.qo0:.4f}; c {a1.c:.2f}, c_N {a1.c * Y_F:.2f}; w {a1.w * 1000:.3f} mm/s; t_st {a1.t_st:.2f} s",
        f"   u_P {a1.u_p:.4f} m/s; r {a1.r:.3f}; s {a1.s:.3f}; rs {a1.r * a1.s:.3f}; theta {to_solid(Y_STOP / Y_F, a1.s):.5f};"
        f" t_b - t_st {a1.t_break() - a1.t_st:.2f}; t_b {a1.t_break():.2f} s",
        f"   LUB {a1.w * (a1.t_st - a1.t_break()) * 1000:.1f} mm",
        f"   numerical t_b {column.run(a1, bulk=True).time_of(Y_STOP):.2f} s",
        "3. longest velocity so that 10 % of a 1 m bed is unused, test column:",
        f"   k (t_st - t_b) = {K * (f.t_st - t_b):.3f}; t_st = {(f.t_st - t_b) / .1:.2f} s; u = {U * f.t_st * .1 / (f.t_st - t_b):.3f} m/s",
    ])
    # exercises
    half = Front(u=2 * U, length=2 * LENGTH)
    e2 = shock(U, f.qn, cn, eps=EPS, rho=RHO)
    q2, _ = loadings(Y_F, 2 * P)
    save("x_exercises", [
        f"1: slope 0.02 m3/kg: speed {wave(.2, .02) * 1000:.2f} mm/s, delay factor {1 + RHO * .02 / EPS:.1f},"
        f" 1 m in {1 / wave(.2, .02):.1f} s, gas {EPS / .2:.2f} s",
        f"2: pressure doubled, same mole flow (u/2): q {q2:.3f}; w {shock(U / 2, q2, 2 * cn) * 1000:.2f} mm/s; t_st {LENGTH / shock(U / 2, q2, 2 * cn):.2f} s (was {1 / e2:.2f})",
        f"3: r for b' cF: 0.2: {math.log(19) * 1.2 / .8:.2f}; 0.8: {math.log(19) * 1.8 / .2:.1f}; 0.05: {math.log(19) * 1.05 / .95:.2f}; ratio 0.8/0.2 {(1.8 / .2) / (1.2 / .8):.1f}",
        f"5: velocity and length doubled: t_st {half.t_st:.2f}, t_b {half.t_break():.2f}, LUB {half.w * (half.t_st - half.t_break()):.3f} m",
        f"6: k from 1 % to 50 % of theta = 1.70 s, r = 0.25: {(front_time(.5, 1, .25) - front_time(.01, 1, .25)) / 1.70:.2f} 1/s"
        f" ({front_time(.5, 1, .25):.3f}, {front_time(.01, 1, .25):.3f})",
        f"7: smaller pellet 0.8 mm: k {4 * K:.1f}; t_b {Front(k=4 * K).t_break():.2f} s; gain {Front(k=4 * K).t_break() - t_b:.2f} s"
        f" = {100 * (Front(k=4 * K).t_break() / t_b - 1):.1f} %; bed 0.25 m: {Front(length=.25).t_break():.2f} -> {Front(length=.25, k=4 * K).t_break():.2f}"
        f" = {100 * (Front(length=.25, k=4 * K).t_break() / Front(length=.25).t_break() - 1):.0f} %",
        f"9: tube 0.1 m: numerical t_b {column.run(Front(length=.1), cells=200).time_of(Y_STOP):.2f} s; t_st {Front(length=.1).t_st:.2f}, t_b {Front(length=.1).t_break():.2f}, used {100 * Front(length=.1).t_break() / Front(length=.1).t_st:.0f} %",
        f"8: limit 5 % N2: t_b {f.t_break(.05):.2f} s; 0.1 %: {f.t_break(.001):.2f}; 1 %: {t_b:.2f}",
    ])

    # plot data
    ys = [Y_F * i / 200 for i in range(201)]
    table("ch12-isotherm.csv", ("p", "q"), [(P * y, loadings(y)[0]) for y in ys])
    table("ch12-speeds.csv", ("p", "w"), [(P * y, 1000 * wave(U, slope(y))) for y in ys])
    # loading a bed at constant velocity with equilibrium only: impossible profile and shock at 15 s
    table("ch12-desorb.csv", ("t", "p"), [(LENGTH / wave(U, slope(y)), P * y) for y in ys])
    th = [i / 400 for i in range(1, 400)]
    table("ch12-front.csv", ("x", "r90", "r25", "r05"), [
        (x, *(None_guard(front_theta(x, 1.0, r)) for r in (.8, .25, .05))) for x in [-12 + .1 * i for i in range(241)]])
    table("ch12-profiles.csv", ("z", *[f"t{int(t)}" for t in sim.snap_t]),
          [(z, *(q[i] / f.qn for q in sim.snap_q)) for i, z in enumerate(sim.z)][::2])
    table("ch12-breakthrough.csv", ("t", "exact", "ideal"), [
        (t, 100 * f.y_out(t), 100 * Y_F * (t >= f.t_st)) for t in [20 + .1 * i for i in range(201)]])
    table("ch12-numeric.csv", ("t", "y"), [(t, 100 * sim.y_at(t)) for t in [24 + i * 1.0 for i in range(15)]])
    table("ch12-usable.csv", ("L", "used", "slow"), [
        (L, *(max(0, 100 * Front(length=L, k=k).t_break() / Front(length=L, k=k).t_st) for k in (K, K / 2)))
        for L in [.08 + .02 * i for i in range(97)]])

    def rec(value, unit, note):
        return {"value": round(value, 5), "unit": unit, "tag": "computed", "retrieved": "2026-12-24",
                "note": note, "source": "companion/ch12/bed_waves.py"}
    publish("ch12", {
        "column_front_speed": rec(f.w, "m/s", "N2 front in the clean test column, feed air, 6.40 atm, 23 C"),
        "column_stoichiometric_time": rec(f.t_st, "s", "test column, clean bed full of O2, isothermal"),
        "column_breakthrough_time": rec(t_b, "s", "same column, outlet N2 1 mol per cent, k = 0.7 1/s, no dispersion, isothermal"),
        "column_unused_length": rec(lub, "m", "same column and limit"),
        "column_zone_length": rec(f.zone(), "m", "loading from 5 to 95 per cent of the feed loading"),
        "column_outlet_velocity": rec(f.u_p, "m/s", "superficial velocity of O2 ahead of the front")})


def None_guard(v):
    return min(max(v, 1e-6), 1 - 1e-6)


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    main()
