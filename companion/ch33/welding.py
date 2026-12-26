"""Chapter 33: every number of the welding chapter.

    python companion/ch33/welding.py

Heat input, line-source cooling, cooling time 800-500 C, carbon equivalent and hardness,
preheat and hydrogen escape, shrinkage and distortion, groove area, bend strain,
radiographic contrast, and the window of heat input and preheat.
Units inside: mm, s, J, W, C; Q in kJ/mm where a published formula wants it.
"""
from __future__ import annotations

import csv
import io
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
STEEL = {"c": constant("weld_steel_c"), "si": constant("weld_steel_si"), "mn": constant("weld_steel_mn"),
         "cr": constant("weld_steel_cr"), "ni": constant("weld_steel_ni"), "mo": constant("weld_steel_mo"),
         "cu": constant("weld_steel_cu"), "v": constant("weld_steel_v")}
ETA = constant("weld_efficiency_smaw")
HD = constant("weld_hydrogen")
INTERPASS = constant("weld_interpass_project")           # C, draft procedure of appendix D
SHELL, RING = constant("weld_shell_wall"), constant("weld_ring_thickness")     # mm
T0 = constant("weld_start_temperature")
F_BUTT, F_FILLET = 0.9, 0.67                     # shape factors, dillingerweld
ALPHA = constant("weld_steel_expansion")
RHOC = constant("weld_steel_heat") * constant("weld_steel_density_200") * 1e-9      # J/(mm3 K)
RHO = constant("weld_steel_density_20") * 1e-9          # kg/mm3
E, SY = constant("weld_steel_modulus"), constant("weld_steel_yield")
RCAL = 1.987204


# ---- a. heat ----------------------------------------------------------------
def heat_input(u, i, v, eta=ETA):
    """Volt, ampere, mm/s -> (arc power W, arc energy kJ/mm, heat input kJ/mm)."""
    return u * i, u * i / v / 1000, eta * u * i / v / 1000


def deposit_area(kg_per_h, v):
    """Cross section of one pass (mm2): volume laid per second over the speed."""
    return kg_per_h / 3600 / RHO / v


# ---- b, c. cooling ----------------------------------------------------------
def line_thick(q, r, t, k, a):
    """Rise of temperature (K): line of q J/mm on the surface of a thick plate."""
    return q / (2 * math.pi * k * t) * math.exp(-r * r / (4 * a * t))


def line_thin(q, y, t, d, k, a):
    """The same in a plate of thickness d whose temperature is even through d."""
    return q / (d * math.sqrt(4 * math.pi * k * (k / a) * t)) * math.exp(-y * y / (4 * a * t))


# [start: t85]
def t85(q, d, t0, f2, f3):
    """Cooling time 800-500 C (s): heat input q (kJ/mm), thickness d (mm), start t0 (C).
    Returns (thick-plate value, thin-plate value); the larger one is valid."""
    thick = (6700 - 5 * t0) * q * (1 / (500 - t0) - 1 / (800 - t0)) * f3
    thin = ((4300 - 4.3 * t0) * 1e5 * q**2 / d**2
            * (1 / (500 - t0)**2 - 1 / (800 - t0)**2) * f2)
    return thick, thin
# [end: t85]


def transition(q, t0):
    """Thickness (mm) at which the two values are equal (equal shape factors)."""
    a, b = t85(q, 1.0, t0, 1, 1)
    return math.sqrt(b / a)


def h_limit(time, d, t0, f2, f3):
    """Heat input (kJ/mm) at which the larger of the two values equals `time`:
    the smaller of the two solutions, thick (linear) and thin (square root)."""
    thick, thin = t85(1.0, d, t0, f2, f3)
    return min(time / thick, math.sqrt(time / thin))


def line_plate(q, t, d, k, a, images=60):
    """Rise (K) on the seam of a plate of finite thickness: the line source and its mirror
    images in the two faces; r = 0 for the source itself, 2 n d for the images."""
    s = 1 + 2 * sum(math.exp(-(n * d)**2 / (a * t)) for n in range(1, images))
    return q / (2 * math.pi * k * t) * s


def t85_plate(q, d, t0):
    """Cooling time (s) of the same model solved for the finite plate, shape factor 1."""
    k, rc = implied(t0)

    def when(temp):
        lo, hi = 1e-2, 1e5
        for _ in range(100):
            mid = math.sqrt(lo * hi)
            lo, hi = (mid, hi) if line_plate(1000 * q, mid, d, k, k / rc) > temp - t0 else (lo, mid)
        return lo
    return when(500) - when(800)


def implied(t0=20.0):
    """Conductivity W/(mm K) and rho*c J/(mm3 K) hidden in the two fitted coefficients."""
    k = 1000 / (2 * math.pi * (6700 - 5 * t0))
    krc = 1e6 / (4 * math.pi * (4300 - 4.3 * t0) * 1e5)
    return k, krc / k


# ---- d. steel ---------------------------------------------------------------
def ce(s=STEEL):
    return s["c"] + s["mn"] / 6 + (s["cr"] + s["mo"] + s["v"]) / 5 + (s["ni"] + s["cu"]) / 15


def cet(s=STEEL):
    return s["c"] + (s["mn"] + s["mo"]) / 10 + (s["cr"] + s["cu"]) / 20 + s["ni"] / 40


# [start: hv]
def hardness(t, s=STEEL):
    """Yurioka: highest hardness of the heat-affected zone, cooling time t (s), no boron."""
    c, si, mn, cr, ni, mo, cu, v = (s[k] for k in ("c", "si", "mn", "cr", "ni", "mo", "cu", "v"))
    ce1 = c + si / 24 + mn / 6 + cu / 15 + ni / 12 + cr / 8 + mo / 4
    ce2 = c + si / 24 + mn / 5 + cu / 10 + ni / 18 + cr / 5 + mo / 2.5 + v / 5
    ce3 = c + mn / 3.6 + cu / 20 + cr / 5 + ni / 9 + mo / 4
    hm = 884 * c * (1 - 0.3 * c * c) + 294
    hb = 145 + 130 * math.tanh(2.65 * ce2 - 0.69)
    tm, tb = math.exp(10.6 * ce1 - 4.8), math.exp(6.2 * ce3 + 0.74)
    x = 4 * math.log(t / tm) / math.log(tb / tm) - 2
    return 0.5 * (hm + hb) - 0.455 * (hm - hb) * math.atan(x), hm, hb, tm, tb
# [end: hv]


def time_for_hardness(hv, s=STEEL):
    """Inverse of `hardness`: cooling time (s) at which the relation gives hv."""
    _, hm, hb, tm, tb = hardness(1.0, s)
    x = math.tan(((hm + hb) / 2 - hv) / (0.455 * (hm - hb)))
    return tm * (tb / tm)**((x + 2) / 4)


def moving_radius(power, v, dT, k, a):
    """Distance (mm) from the seam whose peak rise is dT, for the moving point source."""
    def peak(r):
        out = 0.0
        for i in range(-100, 2500):
            back = i * .04
            R = math.hypot(back, r)
            out = max(out, power / (2 * math.pi * k * R) * math.exp(-v * (R - back) / (2 * a)))
        return out
    lo, hi = 1.0, 30.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if peak(mid) > dT else (lo, mid)
    return lo


def peak_radius(q, dT, rhoc):
    """Distance (mm) from a line source on a thick plate whose peak rise is dT."""
    return math.sqrt(2 * q / (math.pi * math.e * rhoc * dT))


# ---- e. hydrogen and preheat ------------------------------------------------
def preheat(d, q, hd=HD, c=None):
    """Method B of EN 1011-2 as quoted by Dillinger; returns the five terms and the sum."""
    c = cet() if c is None else c
    terms = (697 * c, 160 * math.tanh(d / 35), 62 * hd**0.35, (53 * c - 32) * q, -328.0)
    return terms, sum(terms)


def diffusivity(celsius):
    """mm2/s; relation fitted below 150 C."""
    return (constant("weld_hydrogen_d0") * 100
            * math.exp(-constant("weld_hydrogen_ea") / (RCAL * (celsius + 273.15))))


def escape_time(depth, celsius):
    """Time constant (s) of the slowest profile: surface at 0, no flow at `depth`."""
    return 4 * depth**2 / (math.pi**2 * diffusivity(celsius))


def left(t, depth, celsius, terms=200):
    """Share of the hydrogen that remains after t seconds (even at the start)."""
    tau = escape_time(depth, celsius)
    return sum(8 / math.pi**2 / (2 * n + 1)**2 * math.exp(-(2 * n + 1)**2 * t / tau) for n in range(terms))


def left_short(t, depth, celsius):
    """The same while the loss has not reached the closed side: 1 - (2/L) sqrt(D t/pi)."""
    return 1 - 2 / depth * math.sqrt(diffusivity(celsius) * t / math.pi)


# ---- f. shrinkage -----------------------------------------------------------
def bar_residual(dT):
    """Bar between rigid walls, heated by dT and cooled: stress left (MPa)."""
    return max(0.0, min(SY, E * ALPHA * dT - SY))


def shrink(q, d, n=1):
    """Transverse shrinkage (mm) of n passes of q J/mm in a free plate."""
    return n * ALPHA * q / (RHOC * d)


def thin_reach(q, d, dT):
    """Half width (mm) of the strip whose peak rise exceeds dT, thin plate."""
    return q / (d * RHOC * dT * math.sqrt(2 * math.pi * math.e))


# ---- g. groove --------------------------------------------------------------
def groove(d, angle, gap, face, double=False):
    """Area (mm2) of a V groove: angle in degrees, root gap and root face in mm."""
    v = (d - face)**2 * math.tan(math.radians(angle / 2))
    return gap * d + (v / 2 if double else v)


# ---- i. radiography ---------------------------------------------------------
def contrast(path, mu):
    return 1 - math.exp(-mu * path)


def crack_path(height, opening, tilt):
    """Length of the ray (mm) inside a flat gap tilted by `tilt` degrees from the ray."""
    if tilt == 0:
        return height
    s = math.sin(math.radians(tilt))
    return min(height / math.cos(math.radians(tilt)), opening / s)


def series(name, header, rows):
    """Write the CSV of a figure, only when it changed (else the figure would look stale)."""
    os.makedirs(DATA, exist_ok=True)
    path, fh = os.path.join(DATA, name + ".csv"), io.StringIO()
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(header)
    w.writerows([[f"{x:.6g}" for x in r] for r in rows])
    if not os.path.exists(path) or open(path, encoding="utf-8").read() != fh.getvalue():
        with open(path, "w", encoding="utf-8", newline="") as out:
            out.write(fh.getvalue())


def small():
    return heat_input(constant("weld_voltage_small"), constant("weld_current_small"), constant("weld_speed_small"))


def large():
    return heat_input(constant("weld_voltage_large"), constant("weld_current_large"), constant("weld_speed_large"))


def window(d, f2, f3, target, tmax):
    """For each start temperature: lowest and highest heat input that meet all limits."""
    rows = []
    for t0 in range(0, 251, 5):
        ok = [q / 200 for q in range(100, 801)
              if preheat(d, q / 200)[1] <= t0 and hardness(max(t85(q / 200, d, t0, f2, f3)))[0] <= target
              and max(t85(q / 200, d, t0, f2, f3)) <= tmax]
        if ok:
            rows.append((t0, min(ok), max(ok)))
    return rows


def project_seams(peak):
    """Calculated life (years) of two seams of the project vessel, with the functions of chapter 31,
    at sea level and with the pressure range of Herat; then the main cycles alone, for a hand check."""
    from ch31 import report31 as r, vessel31 as v
    tc = r.CHOSEN - r.CA
    dm, s = r.D + 2 * r.CA + tc, r.mean_range(r.CHOSEN)
    junction = max(v.junction(x / 2, r.RC, tc)[1] for x in range(300))
    girth = junction + .5 * (v.offset_factor(1, tc) - 1)
    out = [f"project: t_c {tc:.0f}, D_m {dm:.0f} mm, {r.PER_YEAR:.0f} cycles a year, hoop {s:.2f} MPa"]
    for place, dp in (("sea level", r.DP), ("Herat", read("design", "vessel_pressure_range_herat") / 10)):
        hist = [(r.PER_YEAR, dp), (r.c("upsets_per_year"), r.PD), (1, 1.43 * r.PD)]
        span = lambda kk, cat=90.0: 1 / v.damage(hist, kk * s / r.DP, cat=cat)                        # noqa: E731
        out.append(f"{place}, range {10 * dp:.2f} bar")
        for w in (0, .2, peak):
            k = v.seam_factor(dp, dm, tc, r.OVAL, 1, w)
            out.append(f"  L1, peak {w:.2f} mm: K {k:.2f}, {k * s * dp / r.DP:.1f} MPa, {span(k):.1f} y")
        out.append(f"  C2: K {girth:.2f} (no offset {junction:.2f}), {girth * s * dp / r.DP:.1f} MPa; "
                   f"class 71 {span(girth, 71):.0f} y, class 36 {span(girth, 36):.1f} y")
    seams = [("L1", v.seam_factor(r.DP, dm, tc, r.OVAL, 1, w), 90) for w in (0, peak)] + [("C2", girth, 71), ("C2", girth, 36)]
    for name, k, cat in seams:
        n = v.life(k * s, cat)
        out.append(f"main cycles only, {name}, class {cat}, {k * s:.1f} MPa: {n / 1e6:.2f}e6, {n / r.PER_YEAR:.1f} y")
    return out


def main():
    P1, E1, Q1 = small()
    P2, E2, Q2 = large()
    k, rc = implied()
    a = k / rc
    v1, v2 = constant("weld_speed_small"), constant("weld_speed_large")
    A1, A2 = deposit_area(constant("weld_deposit_small"), v1), deposit_area(constant("weld_deposit_large"), v2)
    hm = constant("weld_melting_energy")
    write_output(__file__, "a_heat", [
        "electrode   U V    I A    P W    v mm/s  E kJ/mm  Q kJ/mm  pass mm2  leg mm",
        f"3.2 mm    {constant('weld_voltage_small'):5.1f} {constant('weld_current_small'):6.1f} {P1:7.1f}  {v1:5.2f}"
        f" {E1:8.4f} {Q1:8.4f} {A1:8.2f} {math.sqrt(2 * A1):7.2f}",
        f"4.0 mm    {constant('weld_voltage_large'):5.1f} {constant('weld_current_large'):6.1f} {P2:7.1f}  {v2:5.2f}"
        f" {E2:8.4f} {Q2:8.4f} {A2:8.2f} {math.sqrt(2 * A2):7.2f}",
        f"metal laid per second, 3.2 mm: {A1 * v1:.2f} mm3; melting it takes {A1 * v1 * hm:.0f} W",
        f"= {A1 * v1 * hm / P1 * 100:.1f} % of the arc power; lost to the room {(1 - ETA) * P1:.0f} W",
        f"into the plates {ETA * P1:.0f} W; heat beyond the melting of the deposit {ETA * P1 - A1 * v1 * hm:.0f} W",
        f"speed 20 % lower: Q = {Q1 / 0.8:.3f} kJ/mm",
    ])

    write_output(__file__, "b_line", [
        f"conductivity hidden in 6700-5 T0 at 20 C: {k * 1000:.1f} W/(m K)",
        f"rho c hidden in the thin-plate coefficient: {rc * 1000:.2f} MJ/(m3 K); a = {a:.2f} mm2/s",
        f"thick plate, Q = {Q1 * 1000:.0f} J/mm, centre line, 20 C start:",
        *(f"  t = {t:4.1f} s  T = {T0 + line_thick(Q1 * 1000, 0, t, k, a):7.1f} C" for t in (4, 8, 12, 20)),
        *(f"  t({T}) = {Q1 * 1000 / (2 * math.pi * k * (T - T0)):.2f} s" for T in (800, 500)),
        f"cooling rate at 650 C: {2 * math.pi * k * (650 - T0)**2 / (Q1 * 1000):.1f} K/s",
        f"spread sqrt(4 a t) at 8 s: {math.sqrt(4 * a * 8):.1f} mm; at 13.1 s: {math.sqrt(4 * a * 13.1):.1f} mm",
        f"energy to heat and melt 1 mm3: 7.81e-6 (700 x 1480 + 270000) = {RHO * (700 * 1480 + 270000):.1f} J",
        "peak 1500 C and 720 C, line source: "
        f"{peak_radius(Q1 * 1000, 1480, rc):.2f}, {peak_radius(Q1 * 1000, 700, rc):.2f} mm;",
        f"  moving source: {moving_radius(ETA * P1, v1, 1480, k, a):.2f}, {moving_radius(ETA * P1, v1, 700, k, a):.2f} mm;"
        f" v r/4a = {v1 * 4.38 / 4 / a:.2f}, {v1 * 6.37 / 4 / a:.2f}",
        f"  line source with rho c = 4.98 MJ/(m3 K): {peak_radius(Q1 * 1000, 1480, .00498):.2f},"
        f" {peak_radius(Q1 * 1000, 700, .00498):.2f} mm",
    ])

    cases = [("shell weld, 10 mm", Q1, SHELL, T0, F_BUTT, F_BUTT), ("ring weld, 40 mm", Q1, RING, T0, F_FILLET, F_FILLET),
             ("ring, 125 C", Q1, RING, 125.0, F_FILLET, F_FILLET), ("ring, 125 C, 4.0 mm", Q2, RING, 125.0, F_FILLET, F_FILLET),
             ("ring, 20 C, 4.0 mm", Q2, RING, T0, F_FILLET, F_FILLET), ("shell, 50 C", Q1, SHELL, 50.0, F_BUTT, F_BUTT),
             ("shell, 150 C", Q1, SHELL, 150.0, F_BUTT, F_BUTT), ("shell, 200 C", Q1, SHELL, 200.0, F_BUTT, F_BUTT),
             ("ring, -5 C", Q1, RING, -5.0, F_FILLET, F_FILLET), ("shell, -5 C", Q1, SHELL, -5.0, F_BUTT, F_BUTT),
             ("bead on 10 mm, 20 C", Q1, SHELL, T0, 1, 1), ("bead on 40 mm, 20 C", Q1, RING, T0, 1, 1),
             ("16 mm, 1.5 kJ/mm, 20 C", 1.5, 16.0, 20.0, .9, .9), ("25 mm, 1.2, 20 C", 1.2, 25.0, 20.0, .67, .67)]
    lines = ["case                     thick s  thin s  t8/5 s   HV   preheat C"]
    res = {}
    for n, q, d, t0, f2, f3 in cases:
        x, y = t85(q, d, t0, f2, f3)
        res[n] = max(x, y)
        lines.append(f"{n:24s} {x:7.2f} {y:7.2f} {max(x, y):7.2f} {hardness(max(x, y))[0]:6.0f} {preheat(d, q)[1]:8.1f}")
    lines += [f"transition thickness, Q = {q:.2f}, {t:.0f} C: {transition(q, t):.1f} mm" for q, t in
              ((Q1, 20.0), (Q2, 125.0), (1.5, 20.0), (3.0, 20.0))]
    lines.append(f"factor of preheat 20 -> 125 C, thick: "
                 f"{t85(1, 40, 125, 1, 1)[0] / t85(1, 40, 20, 1, 1)[0]:.3f}")
    write_output(__file__, "c_t85", lines)
    out = ["plate of finite thickness, Q = 0.95, 20 C, factor 1", "d mm   exact s   larger s   ratio"]
    out += [f"{d:5.1f} {t85_plate(Q1, d, T0):8.2f} {max(t85(Q1, d, T0, 1, 1)):9.2f}"
            f" {t85_plate(Q1, d, T0) / max(t85(Q1, d, T0, 1, 1)):8.2f}" for d in (6, 8, 10, 12, 14.3, 16, 20, 40)]
    low = min((t85_plate(Q1, d / 4, T0) / max(t85(Q1, d / 4, T0, 1, 1)), d / 4) for d in range(24, 100))
    y = res["shell weld, 10 mm"] * t85_plate(Q1, SHELL, T0) / max(t85(Q1, SHELL, T0, 1, 1))
    out += [f"smallest ratio {low[0]:.2f} at {low[1]:.1f} mm", f"shell weld so corrected: {y:.1f} s, {hardness(y)[0]:.0f} HV"]
    write_output(__file__, "c_plate", out)
    series("ch33-t85", ["d", "small", "large", "thick", "exact"],
           [(d / 2, max(t85(Q1, d / 2, 20, .9, .9)), max(t85(Q2, d / 2, 20, .9, .9)), t85(Q1, 40, 20, .9, .9)[0], .9 * t85_plate(Q1, d / 2, 20))
            for d in range(12, 101)])

    h, m, b, tm, tb = hardness(5.0)
    soft = dict(STEEL, c=0.12)
    write_output(__file__, "d_steel", [
        f"CE = {ce():.4f}   CET = {cet():.4f}",
        f"martensite {m:.1f} HV, bainite {b:.1f} HV, t_M {tm:.3f} s, t_B {tb:.2f} s",
        *(f"t = {t:4.1f} s   HV = {hardness(t)[0]:5.1f}   0.12 % C: {hardness(t, soft)[0]:5.1f}"
          for t in (1, 2, 3, 3.4, 5, 7, 7.1, 9.2, 10, 15, 20, 25, 30)),
        f"CE of the steel with 0.12 % C: {ce(soft):.3f}",
        f"peak 1500 C at {peak_radius(Q1 * 1000, 1480, rc):.2f} mm, 1100 C at {peak_radius(Q1 * 1000, 1080, rc):.2f} mm,",
        f"720 C at {peak_radius(Q1 * 1000, 700, rc):.2f} mm from the line source",
    ])
    series("ch33-hardness", ["t", "hv", "soft"],
           [(10**(i / 40), hardness(10**(i / 40))[0], hardness(10**(i / 40), soft)[0]) for i in range(0, 73)])

    rows = ["thickness  term C  term d  term H  term Q  constant  preheat C"]
    for d, q in ((SHELL, Q1), (RING, Q1), (RING, Q2), (25.0, 1.2), (20.0, 1.0)):
        t, s = preheat(d, q)
        rows.append(f"{d:6.0f} mm {t[0]:8.1f}{t[1]:8.1f}{t[2]:8.1f}{t[3]:8.1f}{t[4]:9.0f}{s:10.1f}   Q={q:.2f}")
    rows += [f"ring with hydrogen {x} ml/100 g: {preheat(RING, Q1, x)[1]:.0f} C" for x in (3, 5, 10, 15)]
    rows += [f"{T:4d} C: D = {diffusivity(T):.2e} mm2/s, 5 mm: tau {escape_time(5, T) / 3600:7.2f} h, "
             f"left after 3 h {left(3 * 3600, 5, T) * 100:.0f} %" for T in (20, 50, 100, 125, 150)]
    rows.append(f"left after 24 h at 20 C: {left(86400, 5, 20) * 100:.0f} %; D(125)/D(20): "
                f"{diffusivity(125) / diffusivity(20):.1f}")
    rows.append("left at 20 C: " + ", ".join(f"{h} h {left(h * 3600, 5, 20) * 100:.0f} %" for h in (12, 16)))
    rows.append("short-time formula, 3 h at 20, 50, 100, 125 C: "
                + " ".join(f"{left_short(10800, 5, T) * 100:.1f}" for T in (20, 50, 100, 125)) + " %")
    rows.append("series, the same: " + " ".join(f"{left(10800, 5, T) * 100:.1f}" for T in (20, 50, 100, 125)) + " %")
    rows.append("term of thickness: " + ", ".join(f"{d} mm {160 * math.tanh(d / 35):.0f}" for d in (14.3, 40, 60)))
    y = max(t85(Q2, RING, 70, F_FILLET, F_FILLET))
    rows.append(f"ring at 70 C with the 4 mm electrode: {y:.2f} s, {hardness(y)[0]:.0f} HV")
    write_output(__file__, "e_hydrogen", rows)
    series("ch33-hydrogen", ["h", "c20", "c50", "c125"],
           [(h, *(100 * left(h * 3600 + 1e-3, 5, T) for T in (20, 50, 125)))
            for h in (12 * (i / 60)**2 for i in range(0, 61))])

    dTy = SY / (E * ALPHA)
    p = groove(SHELL, 60, 2, 2)
    n = math.ceil(p / A1)
    eps = 1.4e-5 * 680
    write_output(__file__, "f_shrink", [
        f"dT_y = {dTy:.1f} K;  2 dT_y = {2 * dTy:.0f} K",
        *(f"heated by {x} K: stress left {bar_residual(x):.0f} MPa" for x in (80, 150, 300)),
        f"rho c = {RHOC * 1000:.3f} MJ/(m3 K);  alpha/(rho c) = {ALPHA / RHOC * 1000:.3f} mm3/kJ",
        f"shrinkage of one pass, Q = {Q1:.3f} kJ/mm: {shrink(Q1 * 1000, 10):.3f} mm; {n} passes {shrink(Q1 * 1000, 10, n):.2f} mm",
        f"half width with peak rise over 2 dT_y: {thin_reach(Q1 * 1000, 10, 2 * dTy):.1f} mm",
        f"compression in a plate 1000 mm wide: {SY * 2 * thin_reach(Q1 * 1000, 10, 2 * dTy) / (1000 - 2 * thin_reach(Q1 * 1000, 10, 2 * dTy)):.1f} MPa",
        f"eps = {eps:.5f}, 60 deg V: {2 * eps * math.tan(math.radians(30)):.4f} rad = "
        f"{math.degrees(2 * eps * math.tan(math.radians(30))):.2f} deg; 30 deg: "
        f"{math.degrees(2 * eps * math.tan(math.radians(15))):.2f} deg",
        f"offset over a chord of 300 mm: {eps * math.tan(math.radians(30)) * 150:.2f} mm; bending/hoop 6w/t = "
        f"{6 * eps * math.tan(math.radians(30)) * 150 / 10:.2f}",
        *project_seams(eps * math.tan(math.radians(30)) * 150),
    ])

    series("ch33-bar", ["dT", "s"], [(0, 0), (dTy, -SY), (300, -SY), (300 - 2 * dTy, SY), (0, SY)])

    out = ["d mm  single mm2  double mm2  passes(single)  passes(double)"]
    for d in (10.0, 20.0, 40.0):
        s, w = groove(d, 60, 2, 2), groove(d, 60, 2, 2, True)
        out.append(f"{d:4.0f} {s:10.1f} {w:11.1f} {math.ceil(s / A1):12d} {math.ceil(w / A1):14d}")
    out += [f"passes, 10 mm: {p / A1:.2f} -> {n}; arc time {p * 1000 / (A1 * v1) / 60:.1f} min per metre",
            f"fillet leg {math.sqrt(2 * A1):.2f} mm, throat {math.sqrt(A1):.2f} mm; twice the throat needs "
            f"{4 * A1:.1f} mm2",
            *(f"E = {j}: wall {1.0 * 1000 / (2 * 130 * j):.2f} mm (1.0 MPa, 1000 mm, S = 130 MPa)" for j in (1.0, .85, .7))]
    write_output(__file__, "g_groove", out)

    lim, sc = constant("weld_hardness_limit"), constant("weld_hardness_scatter")
    target = lim - sc
    wr, ws = window(RING, F_FILLET, F_FILLET, target, constant("weld_t85_max")), \
        window(SHELL, F_BUTT, F_BUTT, target, constant("weld_t85_max"))
    write_output(__file__, "h_window", [
        f"target hardness {target:.0f} HV; longest cooling time {constant('weld_t85_max'):.0f} s",
        "ring: T0, Q min, Q max", *(f"  {t:3d}  {x:.2f}  {y:.2f}" for t, x, y in wr if t % 25 == 0),
        "shell: T0, Q min, Q max", *(f"  {t:3d}  {x:.2f}  {y:.2f}" for t, x, y in ws if t % 25 == 0),
        *(f"shell, Q = {Q1:.2f}, start {t}: t8/5 = {max(t85(Q1, 10, t, .9, .9)):.1f} s" for t in (50, 150, 175, 200, 250)),
        *(f"bend, former {x} t: strain {1 / (x + 1) * 100:.0f} %" for x in (3, 4, 6)),
        f"tensile load at {read('design', 'vessel_tensile')} MPa, 19 x 10 mm: {read('design', 'vessel_tensile') * 190 / 1000:.2f} kN",
        f"a at 100 C: 54.0/(473 x 7790) = {54.0 / 473 / 7790 * 1e6:.1f} mm2/s; time for 40 mm {1600 / 14.65:.0f} s",
        f"x at {target:.0f} HV gives {time_for_hardness(target):.2f} s",
        f"ring 125 C: Q min {h_limit(time_for_hardness(target), RING, 125, F_FILLET, F_FILLET):.2f}",
        "shell, Q min and max: " + "; ".join(
            f"{t} C {h_limit(time_for_hardness(target), SHELL, t, F_BUTT, F_BUTT):.2f},"
            f" {h_limit(25, SHELL, t, F_BUTT, F_BUTT):.2f}" for t in (50, 200)),
        "shell at 50 C, Q min with the finite plate: "
        f"{min(q / 1000 for q in range(400, 1500) if F_BUTT * t85_plate(q / 1000, SHELL, 50) >= time_for_hardness(target)):.2f}",
        f"ring at 250 C, Q = {Q2:.2f}: {max(t85(Q2, RING, 250, F_FILLET, F_FILLET)):.1f} s",
    ])
    # the lower edge of the window is where one of the first two conditions is just met
    series("ch33-window-ring", ["t", "lo", "hi"], wr)
    series("ch33-window-shell", ["t", "lo", "hi"], ws)

    mu = constant("weld_iron_attenuation_200kev") * constant("weld_steel_density_20") / 1000 / 10
    out = [f"mu at 200 keV = {mu:.4f} per mm; half-value layer {math.log(2) / mu:.1f} mm",
           f"through 10 mm of steel passes {math.exp(-10 * mu) * 100:.0f} %"]
    out += [f"crack 3 x 0.05 mm, tilt {x:4} deg: path {crack_path(3, .05, x):.3f} mm, contrast "
            f"{contrast(crack_path(3, .05, x), mu) * 100:.1f} %" for x in (0, 2, 5, 10, 14.5, 30)]
    out += [f"pore of 1.5 mm: contrast {contrast(1.5, mu) * 100:.1f} %",
            f"unsharpness F=3, b=12, D=600: {3 * 12 / 600:.3f} mm; D=200: {3 * 12 / 200:.2f} mm"]
    out.append(f"void of 0.2 mm (2 % of 10 mm): contrast {contrast(.2, mu) * 100:.1f} %, reached at "
               f"{math.degrees(math.asin(.05 / .2)):.1f} deg")
    write_output(__file__, "i_xray", out)
    series("ch33-contrast", ["tilt", "crack"],
           [(x / 4, 100 * contrast(crack_path(3, .05, x / 4), mu)) for x in range(0, 121)])

    # the vessel of the project: shell and insert plate, first electrode, steel of this chapter
    out = []
    for name in ("vessel_wall", "vessel_insert_wall"):
        d = read("design", name)
        hot = max(t for t in range(20, 300) if max(t85(Q1, d, t, 1, 1)) <= constant("weld_t85_max"))
        out.append(f"{name} {d:.0f} mm: preheat formula {preheat(d, Q1)[1]:.0f} C")
        out.append(f"  warmest start for 25 s, shape factor 1: {hot} C")
        fill = max(t for t in range(20, 300) if max(t85(Q1, d, t, F_BUTT, F_BUTT)) <= constant("weld_t85_max"))
        out.append(f"  the same, shape factor 0.9: {fill} C; at {INTERPASS:.0f} C with factor 1: "
                   f"{max(t85(Q1, d, INTERPASS, 1, 1)):.1f} s")
        for t in (20, 50):
            x = max(t85(Q1, d, t, F_BUTT, F_BUTT))
            out.append(f"  start {t} C: t8/5 = {x:.1f} s, HV {hardness(x)[0]:.0f}")
        y = max(t85(Q1, d, 50, F_BUTT, F_BUTT)) * t85_plate(Q1, d, 50) / max(t85(Q1, d, 50, 1, 1))
        out.append(f"  start 50 C, finite plate: {y:.1f} s, HV {hardness(y)[0]:.0f}")
    from design.vessel import welds                                          # the weld list of the project
    main4 = [x for x in welds() if x[0] in ("L1", "C1", "C2", "P1")]
    length, area = sum(x[4] for x in main4), main4[0][5]
    assert all(x[5] == area for x in main4)
    out += [f"weld metal {read('design', 'vessel_weld_metal'):.2f} kg, pressure welds "
            f"{read('design', 'vessel_weld_length_pressure'):.2f} m",
            "four main seams alone: "
            f"{area:.1f} mm2 x {length:.0f} mm x 7850 = {area * length * 7850e-9:.2f} kg"]
    write_output(__file__, "n_project", out)

    # examples and exercises
    st = {"c": .16, "si": .25, "mn": .90, "cr": .03, "ni": .03, "mo": .01, "cu": .03, "v": .002}
    q16, q25 = 1.5, 1.2
    x16, x25 = max(t85(q16, 16, 20, .9, .9)), max(t85(q25, 25, 20, .67, .67))
    x25p = max(t85(q25, 25, 100, .67, .67))
    write_output(__file__, "m_examples", [
        f"steel B: CE {ce(st):.4f}, CET {cet(st):.4f}, preheat 16 mm {preheat(16, q16, 5, cet(st))[1]:.1f} C",
        f"16 mm, Q 1.5: thick {t85(q16, 16, 20, .9, .9)[0]:.2f}, thin {t85(q16, 16, 20, .9, .9)[1]:.2f},"
        f" HV {hardness(x16, st)[0]:.0f} (steel A {hardness(x16)[0]:.0f})",
        f"16 mm, finite plate: {F_BUTT * t85_plate(q16, 16, 20):.2f} s, HV {hardness(F_BUTT * t85_plate(q16, 16, 20), st)[0]:.0f}",
        f"steel B: hm {hardness(5, st)[1]:.1f} hb {hardness(5, st)[2]:.1f} tM {hardness(5, st)[3]:.3f} tB {hardness(5, st)[4]:.2f}",
        f"25 mm, Q 1.2, 20 C: {x25:.2f} s, HV {hardness(x25)[0]:.0f}; 100 C: {x25p:.2f} s, HV {hardness(x25p)[0]:.0f}",
        f"25 mm preheat {preheat(25, q25)[1]:.1f} C; terms " + " ".join(f"{z:.1f}" for z in preheat(25, q25)[0]),
        f"Q for t8/5 = 6 s on 25 mm at 100 C: {6 / t85(1, 25, 100, .67, .67)[0]:.3f} kJ/mm; "
        f"speed at 4760 W: {.8 * 4760 / (6 / t85(1, 25, 100, .67, .67)[0] * 1000):.2f} mm/s",
        f"20 mm: single {groove(20, 60, 2, 2):.1f}, double {groove(20, 60, 2, 2, True):.1f} mm2, "
        f"shrinkage {shrink(Q1 * 1000, 20, math.ceil(groove(20, 60, 2, 2) / A1)):.2f} and "
        f"{shrink(Q1 * 1000, 20, math.ceil(groove(20, 60, 2, 2, True) / A1)):.2f} mm",
        f"ring at 20 C with Q 1.5: HV {hardness(max(t85(1.5, 40, 20, .67, .67)))[0]:.0f}",
        f"escape from 10 mm at 125 C: time constant {escape_time(10, 125) / 3600:.1f} h",
        f"exercise 1: arc {24 * 220 / 5:.0f} J/mm, heat input {.8 * 24 * 220 / 5:.0f} J/mm",
        f"exercise 3: transition thickness at 150 C {transition(Q1, 150.0):.1f} mm",
        f"exercise 4: elastic span for 150 K {E * ALPHA * 150:.0f} MPa, left {bar_residual(150):.0f} MPa",
        f"exercise 6: preheat with 15 ml instead of 5: + {preheat(40, Q1, 15)[1] - preheat(40, Q1, 5)[1]:.0f} C",
        f"exercise 8: Q 1.300 at 175 C on 10 mm: {max(t85(1.3, 10, 175, .9, .9)):.1f} s; "
        f"preheat {preheat(10, 1.3)[1]:.0f} C",
        f"exercise 9: tilt for a path of 1.5 mm: {math.degrees(math.asin(.05 / 1.5)):.1f} deg",
        f"self tests: 80 mm ring preheat {preheat(80, Q1)[1]:.0f} C",
        f"110 A, 26 V, 4 mm/s: {.8 * 26 * 110 / 4:.0f} J/mm; HV at 5.5 s {hardness(5.5)[0]:.0f}, at 6 s {hardness(6.0)[0]:.0f}",
        f"halving the hydrogen term: 5 -> 3 lowers preheat by {preheat(40, Q1, 5)[1] - preheat(40, Q1, 3)[1]:.1f} C",
    ])
    rec = lambda v, u, n: {"value": round(v, 4), "unit": u, "note": n, "tag": "computed",           # noqa: E731
                           "source": "companion/ch33/welding.py", "retrieved": "2026-12-25"}
    publish("ch33", {
        "example_t85_shell": rec(res["shell weld, 10 mm"], "s", "cooling time 800-500 C of the shell weld of the example"),
        "example_t85_ring": rec(res["ring weld, 40 mm"], "s", "cooling time 800-500 C of the ring weld, no preheat"),
        "example_t85_ring_corrected": rec(res["ring, 125 C, 4.0 mm"], "s", "the same with 125 C and the larger electrode"),
        "example_preheat_ring": rec(preheat(RING, Q1)[1], "C", "calculated preheat of the ring, before rounding up"),
        "example_carbon_equivalent": rec(ce(), "%", "IIW carbon equivalent of the example certificate"),
        "example_heat_input_shell": rec(Q1, "kJ/mm", "heat input of the shell weld, efficiency 0.8 included"),
        "example_heat_input_ring": rec(Q2, "kJ/mm", "heat input of the corrected ring weld, efficiency 0.8 included"),
    })


if __name__ == "__main__":
    main()
