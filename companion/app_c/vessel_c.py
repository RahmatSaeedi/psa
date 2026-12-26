"""Appendix C: every number of the drawing set of the adsorber vessel.

    python companion/app_c/vessel_c.py

The sizes come from companion/design/vessel.py, the relations for wall,
openings and fatigue from companion/ch31/vessel31.py. Added here: the
stresses along the head, the short plate, wind, period, what-if cases,
and the tables of the appendix. Lengths in mm, stress in MPa.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
import bookdata  # noqa: E402
from ch31 import vessel31 as v  # noqa: E402
from ch32 import internals as s  # noqa: E402
from design import vessel as d  # noqa: E402

PI, G0 = math.pi, d.G0
D, T, CA, P = d.D, d.WALL, d.CA, d.PD
CUT = 1885.0            # the plate of the workshop: pi x inside diameter
WIND_Q = 1.0            # kPa on the projected area (assumed)
QUAKE_10, QUAKE_2, QUAKE_KABUL = 0.15, d.QUAKE_HERAT, d.c31("ss_kabul")   # boyd2007, 0.2 s
YOUNG = 210000.0
MORE = 0.1              # MPa, the rise of pressure that the repairer asks for


def write_output(name, lines):
    bookdata.write_output(__file__, name, [w for x in lines for w in textwrap.wrap(
        x, 76, subsequent_indent="    ", drop_whitespace=True)])


# ---- stresses ---------------------------------------------------------------
def head_area_factor(k=2.0):
    """Area of half an ellipsoid of revolution over pi a^2, a/b = k > 1."""
    ecc = math.sqrt(1 - 1 / k**2)
    return 1 + (1 - ecc**2) / ecc * math.atanh(ecc)


def head_blank(d_mean, flange, k=2.0):
    return math.sqrt(head_area_factor(k) * d_mean**2 + 4 * d_mean * flange)


def shell_blank(inside, t):
    return PI * (inside + t)


def bending_near_head(x, radius, t, p=P):
    """sigma_j = 3 P/(b t)^2 exp(-b x) sin(b x), 1/b = 0.778 sqrt(R t)."""
    b = (3 * (1 - 0.3**2))**0.25 / math.sqrt(radius * t)
    return 3 * p / (b * t)**2 * math.exp(-b * x) * math.sin(b * x), 1 / b


# ---- fit of shell and head --------------------------------------------------
# [start: fit]
def offset(dl):
    """Radial offset of two concentric edges whose girths differ by dl."""
    return dl / (2 * PI)


def offset_bending(e, t, axial):
    """Bending stress across a butt joint with offset e, equal walls."""
    return 3 * axial * e / t


def girth_life(e, category):
    """(stress range, allowed years) of a girth seam, corroded wall.
    Category 90: welded from both sides (C1); 71: from outside only (C2)."""
    t = T - CA
    near = max(v.junction(x / 2, D / 2 + CA, t)[1] for x in range(300))
    k = near + 0.5 * 3 * e / t                    # over the hoop stress
    return k * d.mean_range(T), years(k, category)
# [end: fit]


def years(k, category=90, more=0.0, wall=None):
    """Miner life at k times the hoop range; more = extra range in MPa."""
    dp = d.pressure_range()
    per = k * d.mean_range(wall or T) / dp
    history = [(d.cycles_per_year(), dp + more), (d.UPSETS, P), (1, d.TEST_FACTOR * P)]
    return 1 / v.damage(history, per, cat=category)


# ---- skirt ------------------------------------------------------------------
def bolt_pull(moment, weight, n, circle):
    return 4 * moment / (n * circle) - weight / n


def ring_stress(force, moment, dm, t, left=1.0):
    """(pressed, pulled side) of a thin ring; left = I/I0 beside an opening."""
    axial, bend = force / (PI * dm * t), 4 * moment / (PI * dm**2 * t) / left
    return axial + bend, bend - axial


def left_of_ring(width, dm):
    f = math.asin(width / dm)
    return 1 - (f + math.sin(f) * math.cos(f)) / PI


def groove_area(t, gap, face, angle):
    """Single V without cap: gap over the full wall and two triangles."""
    return gap * t + (t - face)**2 * math.tan(math.radians(angle / 2))


def strainer_rows():
    """Holes of the strainer of N2, row by row. Returns (holes in a row, height of a row, distance of the first
    of seven rows below the crown, ratio with six whole rows, ratio of seven rows as far as they lie in the head)."""
    n, row = round(PI * d.STRAINER_OD / d.PITCH), d.PITCH * math.sqrt(3) / 2
    first = d.STRAINER_TOP - d.STRAINER_T - d.HOLE / 2 - 1 - 6 * row       # last holes 1 mm from the end plate
    u = min(max(-first / (d.HOLE / 2), -1), 1)                             # part of the first row above the crown
    inside = (math.acos(u) - u * math.sqrt(1 - u * u)) / PI
    one = n * PI / 4 * d.HOLE**2 * s.open_screen(d.MESH, d.WIRE) / (PI / 4 * (d.STRAINER_OD - 2 * d.STRAINER_T)**2)
    return n, row, first, 6 * one, (6 + inside) * one


def results():
    r = {"wall": d.wall(), "open": d.openings(), "fat": d.fatigue(), "mass": d.masses(),
         "load": d.support_load(), "strain": d.strainer(), "bill": d.bill(), "fill": d.fill(),
         "poured": d.poured(), "herat": d.fatigue(d.pressure_range_herat())}
    rm = (D + T) / 2
    r["hoop"], r["axial"] = P * rm / T, P * rm / (2 * T)
    r["near"], r["decay"] = bending_near_head(d.FLANGE_EDGE, rm, T)
    r["blank"], r["head_blank"] = d.shell_blank(), d.head_blank()
    r["short"] = r["blank"] - CUT
    r["e"] = offset(r["short"])
    r["bend_e"] = offset_bending(r["e"], T, r["axial"])
    m = r["mass"]
    r["W"], r["hc"] = m["total"] * G0, m["centre"]
    r["area"] = PI / 4 * D**2
    r["volume"] = (r["area"] * d.LENGTH + 2 * PI * D**3 / 24) / 1e9
    dm = D + 2 * T - d.SKIRT
    r["dm"], r["left"] = dm, left_of_ring(d.SKIRT_HOLE, dm)
    r["quake"] = {a: (a * r["W"] * r["hc"], bolt_pull(a * r["W"] * r["hc"], r["W"], d.BOLTS, d.BOLT_CIRCLE))
                  for a in (QUAKE_10, QUAKE_2, QUAKE_KABUL)}
    height = d.Z_N2 - d.Z_BASE
    r["Hw"] = WIND_Q / 1000 * (D + 2 * T) * height
    r["Mw"] = r["Hw"] * height / 2
    r["wind"] = bolt_pull(r["Mw"], m["steel"] * G0, d.BOLTS, d.BOLT_CIRCLE)
    inertia = PI * (dm / 2)**3 * d.SKIRT
    r["period"] = 2 * PI * math.sqrt(m["total"] / 1000 * r["hc"]**3 / (3 * YOUNG * inertia))   # t, mm, N
    r["groove"] = groove_area(T, d.GAP, d.FACE, d.ANGLE)
    r["main_len"] = d.LENGTH - 2 * d.FLANGE_EDGE + 2 * r["blank"]
    return r


R = results()
ROWS = strainer_rows()
TOP_BALLS = d.LENGTH + D / 4 - d.STRAINER_TOP       # level of the upper balls: end of the strainer of N2


def on_top():
    """Balls poured above the zeolite, kg: layer and head without its free space."""
    return sum(m for n, _, m in R["fill"][3:]) - d.RHO_BALLS * R["poured"]["free"]


FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def fa(x, digits=None):
    return (f"{x:.{digits}f}" if digits is not None else str(x)).translate(FA)


PLATE, PIPE, STRUCT = "[SA-516]{.ltr} رده ۷۰", "[SA-106 B]{.ltr} و [SA-105]{.ltr}", "فولاد ساختمانی جوش‌پذیر"
PARTS = [("بدنه استوانه‌ای", "ورق ۸؛ گسترده $1910.1\\times1420$", PLATE),
         ("عدسی بیضوی ۲ به ۱", "ورق ۱۰؛ پس از شکل‌دهی دست‌کم ۸؛ لبه استوانه‌ای ۴۰", PLATE),
         ("ورق میانی کنار [N3]{.ltr}", "ورق ۱۲؛ $360\\times360$، شعاع گوشه ۶۰؛ جرم اضافه بر بدنه", PLATE),
         ("نازل [N1]{.ltr} با فلنج", "[DN 100, PN 16]{.ltr}؛ لوله $114.3\\times8.56$", PIPE),
         ("نازل [N2]{.ltr} با فلنج", "[DN 100, PN 16]{.ltr}؛ لوله $114.3\\times8.56$", PIPE),
         ("نازل [N3]{.ltr} با فلنج", "[DN 150, PN 16]{.ltr}؛ لوله $168.3\\times10.97$", PIPE),
         ("درپوش [N3]{.ltr}", "قطر ۲۸۵، ضخامت ۲۲", "[SA-105]{.ltr}"),
         ("صافی، یکی برای هر نازل اصلی", f"لوله ${d.num(d.STRAINER_OD)}\\times{d.num(d.STRAINER_T)}$، سوراخ ۱۰ با گام ۱۴، توری؛ "
          f"طول درون عدسی: [N1]{{.ltr}} {fa(d.STRAINER_IN, 0)}، [N2]{{.ltr}} {fa(d.STRAINER_TOP, 0)} با ته بدون سوراخ", "فولاد زنگ‌نزن"),
         ("پایه استوانه‌ای", "ورق ۶؛ قطر بیرونی ۶۱۶", STRUCT),
         ("صفحه پایه", "بیرونی ۷۸۰، درونی ۵۰۰، ضخامت ۱۶", STRUCT)]
CLOSING = "closing seam C2 (class 71)"          # name of this joint in design/vessel.py
WELD = {"L1": ("دو لبه ورق بدنه", "longitudinal seam", "پرتونگاری همه طول"),
        "C1": ("بدنه و عدسی پایین", "girth seams", "پرتونگاری همه طول"),
        "C2": ("بدنه و عدسی بالا؛ آخرین درز، فقط از بیرون؛ رده ۷۱", CLOSING, "پرتونگاری همه طول"),
        "P1": ("ورق میانی ۱۲ میلی‌متری و بدنه", "edge of the insert", "پرتونگاری همه طول"),
        "N1": ("لوله [N1]{.ltr} و مرکز عدسی پایین", "crown nozzles N1 N2", "ذرات مغناطیسی و فراصوتی"),
        "N2": ("لوله [N2]{.ltr} و مرکز عدسی بالا", "crown nozzles N1 N2", "ذرات مغناطیسی و فراصوتی"),
        "N3": ("لوله [N3]{.ltr} و ورق میانی", "side port N3", "ذرات مغناطیسی و فراصوتی"),
        "F1": ("لوله و فلنج [N1]{.ltr}", None, "پرتونگاری"), "F2": ("لوله و فلنج [N2]{.ltr}", None, "پرتونگاری"),
        "F3": ("لوله و فلنج [N3]{.ltr}", None, "پرتونگاری"),
        "S1": ("پایه استوانه‌ای و عدسی پایین", "skirt weld (class 71)", "ذرات مغناطیسی"),
        "S2": ("پایه استوانه‌ای و صفحه پایه", None, "دیداری")}
PREP = {"V": "لب‌به‌لب، شیار ۶۰ درجه", "b": "نفوذ کامل، پخ ۴۵ درجه", "2": "دو جوش گوشه، ساق ۶",
        "S": "نفوذ کامل از بیرون؛ لبه پایه مطابق سطح عدسی"}


def write_tables():
    """Bill of material, nozzles and welds, from the published sizes."""
    note = "<!-- written by companion/app_c/vessel_c.py: do not edit -->\n\n"
    out = ["| شماره | قطعه | اندازه | جنس | تعداد | جرم کل (کیلوگرم) |",
           "|:-----:|--------------|----------------------|--------------|:----:|:-------:|"]
    for i, ((_, n, kg, _), (name, size, mat)) in enumerate(zip(R["bill"], PARTS, strict=True), 1):
        out.append(f"| {fa(i)} | {name} | {size} | {mat} | {fa(n)} | {fa(kg, 1)} |")
    out += [f"| | **جمع** | | | | **{fa(R['mass']['steel'], 0)}** |", "",
            ": فهرست قطعات و مواد {#tbl-app-c-bill}", ""]
    save("bill", note, out)
    f1, f3 = d.FLANGE[d.N_DN], d.FLANGE[d.P_DN]
    rows = [("N1", "ورود خوراک و خروج پسماند", "مرکز عدسی پایین", d.Z_N1, "محور", f1, "M16"),
            ("N2", "خروج محصول؛ پر کردن", "مرکز عدسی بالا", d.Z_N2, "محور", f1, "M16"),
            ("N3", "تخلیه جاذب و بازرسی؛ با درپوش", "بدنه", d.Z_PORT, "۰ درجه", f3, "M20")]
    out = ["| نازل | کاربرد | محل | ارتفاع سطح فلنج یا محور | زاویه | پیچ‌ها |",
           "|:-----:|----------------------|------------|:-----------------:|:------:|:--------------:|"]
    out += [f"| [{m}]{{.ltr}} | {a} | {b} | ${z:+.0f}$ | {g} | ${f[5]}\\times\\mathrm{{{bolt}}}$ |"
            for m, a, b, z, g, f, bolt in rows]
    out += ["", ": فهرست نازل‌ها؛ ارتفاع از خط مماس پایین، به میلی‌متر {#tbl-app-c-nozzles}", ""]
    save("nozzles", note, out)
    out = ["| جوش | میان | نوع | ورق، طول (میلی‌متر) | دامنه تنش (مگاپاسکال) | عمر مجاز (سال) | آزمون پیشنهادی |",
           "|:----:|------------------|--------------|:----------:|:--------:|:------:|--------------|"]
    for mark, _, prep, t, length, _ in d.welds():
        a, key, test = WELD[mark]
        rng, life = (fa(R["fat"][key][1], 1), fa(R["fat"][key][2], 0)) if key else ("–", "–")
        out.append(f"| [{mark}]{{.ltr}} | {a} | {PREP["S" if mark == "S1" else prep[0]]} | {fa(d.num(t))}؛ {fa(length, 0)} | {rng} | {life} | {test} |")
    out += ["", ": فهرست جوش‌ها. دامنه تنش و عمر از محاسبه خستگی @sec-ch31 است و جمله‌های آن در درس‌ها آمده است؛ "
            "خط تیره یعنی حساب نشده است {#tbl-app-c-welds}", ""]
    save("welds", note, out)


def save(name, note, lines):
    with open(os.path.join(ROOT, "appendices", "C", f"_C-t-{name}.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(note + "\n".join(lines))


def write_data():
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, "app-c-offset.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["e", "stress", "aligned"])
        base = R["axial"] + R["near"]
        for i in range(0, 51):
            w.writerow([i / 10, round(base + offset_bending(i / 10, T, R["axial"]), 3), round(base, 3)])
    with open(os.path.join(folder, "app-c-head.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["x", "meridional", "hoop", "cylinder"])
        a = (D + T) / 2
        for i in range(0, 101):
            sm, sh = v.head_stress(P, a * i / 100, a, a / 2, T)
            w.writerow([i / 100, round(sm, 3), round(sh, 3), round(R["hoop"], 3)])


def main():
    r, w, f = R, R["wall"], R["fat"]
    o, st, ld, ms = r["open"], r["strain"], r["load"], r["mass"]
    rm = (D + T) / 2
    write_output("b_wall", [
        f"needed: shell {w['shell']:.3f}, head {w['head']:.3f} mm; corroded wall {T - CA:.0f}",
        f"largest static pressure shell {w['mawp_shell']:.1f}, head {w['mawp_head']:.1f} bar",
        f"pressure range {10 * d.pressure_range():.3f} bar, hoop range {d.mean_range(T):.2f} MPa, "
        f"cycles a year {d.cycles_per_year():.0f}",
        "crown nozzle, life for the wall: " + ", ".join(f"{t} mm {years(2, wall=t):.1f} years" for t in (5, 6, 8)),
        "head membrane stress x/a, meridional, hoop: " + "; ".join(
            "%.1f %.1f %.1f" % ((x,) + v.head_stress(P, rm * x, rm, rm / 2, T)) for x in (0, .5, .8, 1)),
        f"factor 3 needs hoop range below {66.67 * .4**(1/3):.1f} / K"])
    write_output("c_blank", [
        f"shell blank {r['blank']:.1f}; pi D {PI*D:.1f}; pi Do {PI*(D+2*T):.1f} mm",
        f"head: factor {head_area_factor():.4f}, blank {r['head_blank']:.1f} mm",
        f"volume {r['volume']:.4f} m3, PS V = {10 * P * r['volume'] * 1000:.0f} bar L"])
    lines = []
    for name, x, t, tn in (("N1 in head", o["crown"], T, d.N_WALL), ("N3 in 12 mm insert", o["port"], d.INSERT, d.P_WALL),
                           ("N3 in 8 mm shell", v.reinforcement(P, D / 2, d.S, T, d.P_OD, d.P_WALL, d.S_PIPE, CA), T, d.P_WALL)):
        lines.append(f"{name}: d {x['d']:.1f}, t_a {t-CA:.2f}, t_n {tn-CA:.2f}, t_r {x['t_r']:.3f}, t_rn {x['t_rn']:.3f}, "
                     f"f_r {x['fr']:.3f}: lost {x['need']:.0f}, wall {x['shell']:.0f}, pipe {x['nozzle']:.0f}, "
                     f"ratio {(x['shell'] + x['nozzle']) / x['need']:.2f}")
    write_output("d_openings", lines)
    lines = []
    for dn, area in ((100, 157), (150, 245)):
        k = d.FLANGE[dn]
        lines.append(f"DN {dn}: G <= {k[1] - k[4]} mm, per bolt at 14.3 bar {d.bolt_force(dn):.0f} N = "
                     f"{d.bolt_force(dn) / area:.1f} MPa, chord {k[1] * math.sin(PI / k[5]):.1f} mm")
    write_output("d_bolts", lines)
    kg = [m for _, _, m in r["fill"]]
    above = sum(kg[1:])
    phi = s.open_plate(d.HOLE, d.PITCH), s.open_screen(d.MESH, d.WIRE)
    write_output("e_support", [
        "fill kg: " + ", ".join(f"{n} {m:.1f}" for n, _, m in r["fill"]),
        f"above the tangent line {above:.1f} kg = {1000 * ld['weight']:.2f} kPa, load {1000 * ld['load']:.2f} kPa, "
        f"force {ld['force'] / 1000:.2f} kN, of design pressure {ld['of_design']:.3f}",
        f"open plate {phi[0]:.4f}, cloth {phi[1]:.4f}, ratio {st['ratio']:.2f}",
        f"end plate {st['end']:.1f}, tube {st['crush']:.2f} MPa; throats {st['holds_low']:.2f}, {st['holds_top']:.2f}, "
        f"alumina {s.throat_of_three(d.ALUMINA_BEAD):.2f} mm",
        f"strainer of N2: {d.STRAINER_TOP:.0f} mm, closed end, ratio {st['ratio_top']:.2f}; ratio 1 needs "
        f"{d.STRAINER_TOP / st['ratio_top']:.0f} mm; velocity in the bore {d.nozzle_velocity()['equalise']:.1f}, "
        f"in the openings {d.nozzle_velocity()['equalise'] / st['ratio_top']:.0f} m/s",
        "rows of holes of N2: %d a row, %.2f mm apart; six rows give %.2f; seven, the first %.1f mm above the crown, %.2f" % (
            ROWS[0], ROWS[1], ROWS[3], -ROWS[2], ROWS[4]),
        f"balls up to z = {TOP_BALLS:.0f} mm; free above {1000 * r['poured']['free']:.1f} L = "
        f"{d.RHO_BALLS * r['poured']['free']:.1f} kg less; poured on top {on_top():.1f}, all {r['poured']['balls']:.1f} kg; "
        f"load with these balls {1000 * ld['load'] - (sum(kg[3:]) - on_top()) * G0 / r['area'] * 1000:.2f} kPa",
        f"grid type, 8 mm, span 200: {s.strip_stress(ld['load'], 200, 8, 4 / 14):.1f} MPa"])
    write_output("f_skirt", [
        f"steel {ms['steel']:.1f}, full {ms['total']:.1f}, test {ms['test']:.1f} kg, W {r['W'] / 1000:.3f} kN, centre {r['hc']:.0f} mm",
        f"period {r['period'] * math.sqrt(1):.4f} s, uplift above a_s = {d.BOLT_CIRCLE / 4 / r['hc']:.3f}",
        *[f"a_s {a}: a_s h_c {a * r['hc']:.0f} mm, M {m / 1e6:.2f} kN m, bolt {t / 1000:.2f} kN" for a, (m, t) in r["quake"].items()],
        f"limit with the whole ring pressing {(d.BASE_OD**2 + d.BASE_ID**2) / (8 * d.BOLT_CIRCLE):.0f} mm",
        f"wind: H {r['Hw'] / 1000:.2f} kN, M {r['Mw'] / 1e6:.2f} kN m, empty bolt {r['wind'] / 1000:.2f} kN",
        "skirt at 0.62 g: I/I0 %.3f, axial %.2f, pressed side %.2f MPa" % (
            r["left"], r["W"] / (PI * r["dm"] * d.SKIRT), ring_stress(r["W"], r["quake"][QUAKE_2][0], r["dm"], d.SKIRT, r["left"])[0])])
    write_output("g_weld", [
        f"hoop {r['hoop']:.2f}, axial {r['axial']:.2f}, near head {r['near']:.2f}, sum {r['axial'] + r['near']:.2f} MPa, 1/beta {r['decay']:.1f}",
        f"groove {r['groove']:.2f} mm2, L1 C1 C2 {r['main_len']:.0f} mm, {d.RHO * r['groove'] * r['main_len']:.2f} kg",
        *[f"{n}: K {x[0]:.2f}, range {x[1]:.1f}, years {x[2]:.0f}" for n, x in f.items()]])
    e = r["e"]
    lines = [f"short {r['short']:.2f}, offset {e:.3f} mm; bending {r['bend_e']:.1f}, sum "
             f"{r['axial'] + r['near'] + r['bend_e']:.1f} MPa, over aligned {1 + r['bend_e'] / (r['axial'] + r['near']):.2f}"]
    for x, c in ((0, 90), (1, 90), (1, 71), (e, 90), (e, 71), (e, 36)):
        rng, y = girth_life(x, c)
        lines.append(f"offset {x:.2f}, class {c}: range {rng:.1f} MPa, {y:.1f} years")
    lines += [f"offset 1: +{offset_bending(1, T, r['axial']):.2f} MPa", f"girth 2+4: {offset(6):.2f} mm"]
    write_output("h_fit", lines)
    lines = [f"Herat, at most {10 * d.pressure_range_herat():.2f} bar: crown weld "
             f"{r['herat']['crown nozzles N1 N2'][1]:.1f} MPa, {r['herat']['crown nozzles N1 N2'][2]:.1f} years"]
    for m in (0, MORE):
        rng = (d.pressure_range() + m) / d.pressure_range() * f["crown nozzles N1 N2"][1]
        lines.append(f"range {10 * (d.pressure_range() + m):.2f} bar: crown weld {rng:.1f} MPa, N {v.life(rng):.3g}, {years(2, more=m):.1f} years")
    write_output("i_plate", lines)
    port8 = v.reinforcement(P, D / 2, d.S, T, d.P_OD, d.P_WALL, d.S_PIPE, CA)
    more_q = (1000 * ld["weight"] + 40) / (1000 * ld["load"])
    t30 = math.tan(PI / 6)
    write_output("x_exercises", [
        f"ex2 {(270 - 180) / 360 * r['blank']:.1f}", f"ex3 {shell_blank(1200, 12):.1f} {12 * PI:.1f} e 6 factor 2.5",
        f"ex4 {v.t_shell(.8, 401, 138 * .7):.2f}",
        f"ex5 {525 * math.sin(PI / 16):.1f}, {PI / 4 * 495**2 / 1000:.1f} kN, {PI / 4 * 495**2 / 16000:.2f} kN",
        f"ex6 {port8['need']:.0f} {port8['shell']:.0f} {port8['nozzle']:.0f}, life in 8 mm {years(2.5):.1f}",
        f"ex7 load {1000 * ld['weight'] + 40:.1f}, x {more_q:.2f}: end {more_q * st['end']:.1f}, tube {more_q * st['crush']:.2f}",
        f"ex9 {groove_area(16, 2, 2, 60):.1f}, {32 + 98 * t30:.1f}", f"ex10 {offset(3):.2f}",
        f"example 1: {shell_blank(400, 6):.1f}, {head_blank(406, 30):.0f}",
        f"example 2: {4 * 62.15 / (8 * 1.12) - 25 / 8:.1f}, {4 * 62.15 / (12 * 1.12) - 25 / 12:.1f}",
        f"example 3: {d.offset_factor(1, 8, 10):.2f}",
        f"tests: 12 mm wall {12 * PI:.1f}; 70 deg {groove_area(8, 2, 2, 70):.1f}; wall 20: {1 + 3 * e / 20:.2f}; "
        f"L 2000: {(r['area'] * 2000 + PI * D**3 / 12) / 1e9:.3f} m3"])
    write_data()
    write_tables()


if __name__ == "__main__":
    main()
