r"""Appendix C: writes the drawing sheets diagrams/app-c-sheet1.tex ... app-c-sheet7.tex to scale.

    python companion/app_c/draw_c.py        then   python tools/build_diagrams.py "app-c-*"

Nobody edits the .tex files of the sheets by hand: every length comes from companion/design/vessel.py.
A view is a scale and an origin; its methods take millimetres of the vessel.
"""
from __future__ import annotations

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from companion.app_c.vessel_c import R, ROOT, ROWS, TOP_BALLS, d, on_top  # noqa: E402

WIDTH = 154.0                                   # paper width of a sheet, mm
D, T, SF = d.D, d.WALL, d.FLANGE_EDGE
RI, RO, H = D / 2, D / 2 + T, D / 4             # inside, outside radius, inside depth of a head
CROWN = H + T                                   # outside of the crown above the tangent line
TEST = d.hydrotest()["pressure"]                # bar, gauge
W1, W2, TL2 = SF, d.LENGTH - SF, d.LENGTH       # girth seams and upper tangent line
# DN: pipe outside, wall, then as d.FLANGE; hub and raised face of the same table (pmflange)
PIPE = {100: (d.N_OD, d.N_WALL, 131, 158), 150: (d.P_OD, d.P_WALL, 184, 212)}
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
STEEL = "fill=cInk!55, draw=cInk, line width=0.25pt"
PART = "fill=c1!18, draw=c1!80!black, line width=0.35pt"
STRAIN = "fill=c3!60, draw=c3!60!black, line width=0.25pt"
CENTRE = "draw=cMuted, line width=0.3pt, dash pattern=on 6pt off 1.5pt on 1pt off 1.5pt"
HIDDEN = "draw=cInkB, line width=0.35pt, dash pattern=on 2.2pt off 1.4pt"
THIN = "draw=cInkB, line width=0.3pt"
THICK = "draw=cInk, line width=0.7pt"
WELD = "fill=c2, draw=c2!70!black, line width=0.2pt"
GREY = "fill=cInk!25, draw=cInk, line width=0.5pt"
DEEP = "fill=c2!55, draw=c2!70!black, line width=0.4pt"


N = d.num                                       # a number as on the published list


def dia(x):
    return rf"\dia\,{N(x)}"


def fa(x):
    return str(x).translate(FA).replace(".", "٫")


class View:
    def __init__(self, out, scale, x0, y0):
        self.out, self.k, self.x0, self.y0 = out, 1 / scale, x0, y0

    def p(self, x, z):
        return f"({self.x0 + x * self.k:.3f}mm,{self.y0 + z * self.k:.3f}mm)"

    def add(self, text):
        self.out.append("  " + text)

    def poly(self, pts, style=STEEL, close=True):
        self.add(rf"\path[{style}] " + "--".join(self.p(*q) for q in pts) + ("--cycle;" if close else ";"))

    def rect(self, x1, z1, x2, z2, style=STEEL):
        self.add(rf"\path[{style}] {self.p(x1, z1)} rectangle {self.p(x2, z2)};")

    def line(self, *pts, style=THICK):
        self.poly(pts, style, close=False)

    def circle(self, x, z, r, style=THICK):
        self.add(rf"\path[{style}] {self.p(x, z)} circle ({r * self.k:.3f}mm);")

    def text(self, x, z, s, opt=""):
        self.add(rf"\node[font=\footnotesize, inner sep=1.2pt, {opt}] at {self.p(x, z)} {{{s}}};")

    def leader(self, x, z, x2, z2, s, side="west"):
        """Point on the part, point of the text (vessel mm)."""
        self.add(rf"\draw[{THIN}] {self.p(x, z)}--{self.p(x2, z2)};")
        self.add(rf"\fill[cInkB] {self.p(x, z)} circle (0.35mm);")
        self.text(x2, z2, s, f"anchor={side}, align=right")

    def dimv(self, z1, z2, xfrom, off, s=None):
        """Vertical dimension; off in paper mm from the point xfrom (sign gives the side)."""
        x = self.x0 + xfrom * self.k + off
        y1, y2 = self.y0 + z1 * self.k, self.y0 + z2 * self.k
        g = math.copysign(1, off)
        for y in (y1, y2):
            self.add(rf"\draw[{THIN}] ({x - off + g:.3f}mm,{y:.3f}mm)--({x + g:.3f}mm,{y:.3f}mm);")
        s = f"{abs(z2 - z1):.0f}" if s is None else s
        room = abs(y2 - y1)
        if room >= 7:
            self.add(rf"\draw[dimline] ({x:.3f}mm,{y1:.3f}mm)--({x:.3f}mm,{y2:.3f}mm) "
                     rf"node[midway, rotate=90, fill=white, inner sep=0.8pt, font=\scriptsize] {{${s}$}};")
        else:
            lo, hi = min(y1, y2), max(y1, y2)
            self.add(rf"\draw[-{{Stealth[length=1.4mm]}}, {THIN}] ({x:.3f}mm,{lo - 3:.3f}mm)--({x:.3f}mm,{lo:.3f}mm);")
            self.add(rf"\draw[-{{Stealth[length=1.4mm]}}, {THIN}] ({x:.3f}mm,{hi + 3:.3f}mm)--({x:.3f}mm,{hi:.3f}mm);")
            self.add(rf"\node[font=\scriptsize, inner sep=0.8pt, anchor={'east' if g < 0 else 'west'}] "
                     rf"at ({x + 0.8 * g:.3f}mm,{(lo + hi) / 2:.3f}mm) {{${s}$}};")

    def dimh(self, x1, x2, zfrom, off, s=None):
        y = self.y0 + zfrom * self.k + off
        a, b = self.x0 + x1 * self.k, self.x0 + x2 * self.k
        g = math.copysign(1, off)
        for x in (a, b):
            self.add(rf"\draw[{THIN}] ({x:.3f}mm,{y - off + g:.3f}mm)--({x:.3f}mm,{y + g:.3f}mm);")
        s = f"{abs(x2 - x1):.0f}" if s is None else s
        if abs(b - a) >= 9:
            self.add(rf"\draw[dimline] ({a:.3f}mm,{y:.3f}mm)--({b:.3f}mm,{y:.3f}mm) "
                     rf"node[midway, fill=white, inner sep=0.8pt, font=\scriptsize] {{${s}$}};")
        else:
            lo, hi = min(a, b), max(a, b)
            self.add(rf"\draw[-{{Stealth[length=1.4mm]}}, {THIN}] ({lo - 3:.3f}mm,{y:.3f}mm)--({lo:.3f}mm,{y:.3f}mm);")
            self.add(rf"\draw[-{{Stealth[length=1.4mm]}}, {THIN}] ({hi + 3:.3f}mm,{y:.3f}mm)--({hi:.3f}mm,{y:.3f}mm);")
            self.add(rf"\node[font=\scriptsize, inner sep=0.8pt, anchor=west] at ({hi + 3.2:.3f}mm,{y:.3f}mm) {{${s}$}};")

    def balloon(self, x, z, x2, z2, s, colour="c2"):
        self.add(rf"\draw[{THIN}] {self.p(x, z)}--{self.p(x2, z2)};")
        self.add(rf"\node[circle, draw={colour}, line width=0.7pt, fill=white, inner sep=0.6pt, "
                 rf"minimum size=6mm, font=\scriptsize] at {self.p(x2, z2)} {{{s}}};")


# ---- parts, drawn in vessel coordinates (x from the axis, z from the lower tangent line) ----
def head_curve(r, depth, x1, x2, n=48):
    """Points of the ellipse from x1 to x2, height above its tangent line."""
    a1, a2 = math.asin(min(x1 / r, 1)), math.asin(min(x2 / r, 1))
    return [(r * math.sin(a1 + (a2 - a1) * i / n), depth * math.cos(a1 + (a2 - a1) * i / n)) for i in range(n + 1)]


def head(v, up, part=STEEL, sides=(-1, 1), far=RO):
    """One head in section with the hole of the crown nozzle; far = cut at this radius."""
    f = (lambda z: TL2 + z) if up else (lambda z: -z)
    hole = d.N_OD / 2
    outer, inner = head_curve(RO, H + T, hole, min(far, RO)), head_curve(RI, H, hole, min(far, RI))
    for s in sides:
        pts = [(s * x, f(z)) for x, z in outer]
        if far >= RO:
            pts += [(s * RO, f(-SF)), (s * RI, f(-SF))]
        v.poly(pts + [(s * x, f(z)) for x, z in reversed(inner)], part)


def nozzle(v, dn, start, face, x0=0.0, side=False, blind=False, sides=(-1, 1)):
    """Pipe from start to its weld-neck flange with the face at `face`; side = along +x at the height x0."""
    od, wall, hub, raised = PIPE[dn]
    out, k, b, h = d.FLANGE[dn][:4]
    g = math.copysign(1, face - start)

    def m(r, z):                                   # radius, distance back from the face
        q = face - g * z
        return (q, x0 + r) if side else (x0 + r, q)
    ri, length = od / 2 - wall, abs(face - start)
    for s in sides:
        v.poly([m(s * ri, length), m(s * od / 2, length), m(s * od / 2, h), m(s * ri, h)])
        v.poly([m(s * r, z) for r, z in ((ri, 0), (raised / 2, 0), (raised / 2, 2), (out / 2, 2), (out / 2, b),
                                         (hub / 2, b), (od / 2, h), (ri, h))])
        v.line(m(s * k / 2, -b - 6 if blind else -6), m(s * k / 2, b + 8), style=CENTRE)
    if blind:
        v.poly([m(r, z) for r, z in ((-out / 2, -2), (out / 2, -2), (out / 2, -2 - b), (-out / 2, -2 - b))], PART)


def strainer(v, up, sides=(-1, 1), stub=None):
    f = (lambda z: TL2 + z) if up else (lambda z: -z)
    face = stub or ((d.Z_N2 - TL2) if up else -d.Z_N1)
    tip, ro, t = H - (d.STRAINER_TOP if up else d.STRAINER_IN), d.STRAINER_OD / 2, d.STRAINER_T
    for s in sides:
        v.rect(s * (ro - t), f(tip), s * ro, f(face), STRAIN)
    v.rect(-ro if -1 in sides else 0, f(tip), ro, f(tip + t), STRAIN)


COLOUR = ("c4!20", "c3!22", "c1!12", "c4!20", "c4!20")


def filling(v, top=True, only=range(5)):
    """The five layers; the balls fill the lower head, and the upper one up to the end of the strainer of N2."""
    lay = d.layers()
    for i, up in ((0, False), (4, True)):
        if i not in only or up and not top:
            continue
        f = (lambda z: TL2 + z) if up else (lambda z: -z)
        side = RI * math.sqrt(1 - ((TOP_BALLS - TL2) / H)**2) if up else 0       # where the level balls meet the head
        pts = [(x, f(z)) for x, z in head_curve(RI, H, side, RI)]
        v.poly([(-x, z) for x, z in reversed(pts)] + pts, f"fill={COLOUR[i]}, draw=none")
    for i in range(1, 4 if top else 2):
        if i not in only:
            continue
        (_, a, b, _), c = lay[i], COLOUR[i]
        v.rect(-RI, a, RI, b, f"fill={c}, draw=cRule, line width=0.2pt")


def shell(v, z1=W1, z2=W2):
    v.rect(-RO, z1, -RI, z2)
    e = d.INSERT_SIZE / 2
    lo, hi, rp = d.Z_PORT - e, d.Z_PORT + e, d.P_OD / 2
    slope = 4 * (d.INSERT - T)
    v.rect(RI, z1, RO, lo)
    v.rect(RI, hi, RO, z2)
    ri2 = RI + d.INSERT
    v.poly([(RI, lo), (RO, lo), (ri2, lo + slope), (ri2, d.Z_PORT - rp), (RI, d.Z_PORT - rp)])
    v.poly([(RI, hi), (RO, hi), (ri2, hi - slope), (ri2, d.Z_PORT + rp), (RI, d.Z_PORT + rp)])


def skirt(v, sides=(-1, 1)):
    b, t = d.Z_BASE, d.BASE_T
    for s in sides:
        v.rect(s * d.BASE_ID / 2, b, s * d.BASE_OD / 2, b + t)
        v.rect(s * (RO - d.SKIRT), b + t, s * RO, d.Z_SKIRT)
        x = s * d.BOLT_CIRCLE / 2
        v.line((x, b - 30), (x, b + t + 30), style=CENTRE)


def crown(up, r=d.N_OD / 2):
    """Height of the inside of the head at the pipe wall."""
    z = head_curve(RI, H, r, RI, 1)[0][1]
    return TL2 + z if up else -z


def elevation(v, bed=True):
    if bed:
        filling(v)
    shell(v)
    for up, face in ((True, d.Z_N2), (False, d.Z_N1)):
        head(v, up)
        nozzle(v, 100, crown(up), face)
        strainer(v, up)
    nozzle(v, 150, RI, d.PORT_FACE, d.Z_PORT, side=True, blind=True)
    skirt(v)
    v.line((0, d.Z_N1 - 60), (0, d.Z_N2 + 50), style=CENTRE)
    v.line((-RO - 30, d.Z_PORT), (d.PORT_FACE + 60, d.Z_PORT), style=CENTRE)


# ---- sheet frame -------------------------------------------------------------
class Sheet:
    def __init__(self, n, title, height, scale, note="مقیاس‌ها برای چاپ با اندازه اصلی است"):
        self.n, self.title, self.height, self.scale, self.note = n, title, height, scale, note
        self.out: list[str] = []

    def view(self, scale, x0, y0):
        return View(self.out, scale, x0, y0)

    def label(self, x, y, s, opt=""):
        self.out.append(rf"  \node[font=\footnotesize, inner sep=1.2pt, {opt}] at ({x}mm,{y}mm) {{{s}}};")

    def heading(self, x, y, s):
        self.label(x, y, rf"\textbf{{{s}}}", "align=center")

    def bar(self, x, y, scale, length):
        """Graphic scale: stays true when the page is reduced."""
        k = length / scale / 4
        for i in range(4):
            style = "fill=cInk, draw=cInk" if i % 2 == 0 else "fill=white, draw=cInk"
            self.out.append(rf"  \path[{style}, line width=0.3pt] ({x + i * k:.3f}mm,{y}mm) rectangle ({x + (i + 1) * k:.3f}mm,{y + 1.4}mm);")
        for i in (0, 2, 4):
            self.out.append(rf"  \node[font=\scriptsize, inner sep=1pt, anchor=south] at ({x + i * k:.3f}mm,{y + 1.4}mm) {{${length * i / 4:.0f}$}};")
        self.out.append(rf"  \node[font=\scriptsize, inner sep=1pt, anchor=west] at ({x + 4 * k + 2.5:.3f}mm,{y + 0.7}mm) {{$\mathrm{{mm}}$}};")

    def write(self):
        w, h = WIDTH, self.height
        o = [f"% Appendix C, sheet {self.n}: written by companion/app_c/draw_c.py; do not edit.",
             r"\input{_preamble}", r"\newcommand{\dia}{\text{Ø}}", r"\begin{document}", r"\babelsublr{\begin{tikzpicture}[font=\small]"]
        o += self.out
        o += [rf"  \draw[cInk, line width=0.8pt] (0,-20mm) rectangle ({w}mm,{h}mm);",
              rf"  \draw[cInk, line width=0.5pt] (0,0)--({w}mm,0) (104mm,0)--(104mm,-20mm) (58mm,0)--(58mm,-20mm)"
              rf" (0,-12mm)--({w}mm,-12mm);",
              rf"  \node[font=\footnotesize\bfseries, align=center, text=c5!85!black] at (81mm,-6mm) {{نمونه آموزشی\\برای ساخت صادر نشده است}};",
              rf"  \node[font=\footnotesize, align=center] at (129mm,-6mm) {{\textbf{{{self.title}}}\\مخزن جاذب پروژه}};",
              rf"  \node[font=\footnotesize] at (129mm,-16mm) {{برگه {fa(self.n)} از ۷}};",
              rf"  \node[font=\footnotesize] at (100mm,-16mm) [anchor=east] {{ویرایش آموزشی}};",
              rf"  \node[font=\footnotesize] at (62mm,-16mm) [anchor=west] {{$\mathrm{{Rev.\,0}}$}};",
              rf"  \node[font=\footnotesize, align=center] at (29mm,-6mm) {{مقیاس: {self.scale}\\اندازه‌ها به میلی‌متر}};",
              r"  \node[font=\footnotesize] at (29mm,-16mm) {از روی نقشه اندازه نگیرید};",
              r"\end{tikzpicture}}", r"\end{document}", ""]
        path, text = os.path.join(ROOT, "diagrams", f"app-c-sheet{self.n}.tex"), "\n".join(o)
        if os.path.exists(path):                    # an unchanged sheet keeps its date, so its PDF stays current
            with open(path, encoding="utf-8") as fh:
                if fh.read() == text:
                    return
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)


# ---- the seven sheets --------------------------------------------------------
def sheet1():
    s = Sheet(1, "نقشه چیدمان کلی", 160, "۱ به ۲۰")
    v = s.view(20, 47, 56)
    v.circle(0, d.Z_HOLE, d.SKIRT_HOLE / 2, HIDDEN)
    elevation(v)
    x = -RO
    v.dimv(d.Z_BASE, 0, x, -13)
    v.dimv(0, TL2, x, -13)
    v.dimv(d.Z_N1, 0, x, -6.5)
    v.dimv(d.Z_BASE, d.Z_N2, x, -21)
    v.dimv(0, d.Z_PORT, x, -6.5)
    v.dimv(0, d.Z_N2, RO, 27)
    v.dimh(0, d.PORT_FACE, 445, 4)
    v.dimh(-RI, RI, 1180, 0.001, dia(D))
    v.dimh(-d.BASE_OD / 2, d.BASE_OD / 2, d.Z_BASE, -5, dia(d.BASE_OD))
    v.text(0, 900, "زئولیت")
    v.text(-140, 75, "آلومینا")
    v.leader(200, 1420, 440, 1300, "گلوله سرامیکی")
    v.leader(43, 1615, 440, 1470, "صافی")
    v.leader(180, -80, 440, -165, "گلوله سرامیکی")
    v.leader(RO - 3, -330, 440, -330, "پایه استوانه‌ای")
    for name, a, c in (("N1", (57, -285), (-420, -420)), ("N2", (110, 1790), (330, 1790)), ("N3", (420, 380), (560, 700))):
        v.balloon(*a, *c, name, "c1")
    v.line((-RO - 30, 0), (RO + 560, 0), style=CENTRE)
    v.text(RO + 210, -45, "مبنای ارتفاع", "anchor=west")
    q = s.view(20, 124, 125)
    q.circle(0, 0, d.BASE_OD / 2, THIN)
    q.circle(0, 0, RO, "fill=cFill, " + THICK)
    q.circle(0, 0, d.BOLT_CIRCLE / 2, CENTRE)
    for i in range(d.BOLTS):
        a = math.radians(22.5 + 45 * i)
        q.circle(d.BOLT_CIRCLE / 2 * math.sin(a), d.BOLT_CIRCLE / 2 * math.cos(a), 9, "fill=white, " + THIN)
    q.circle(0, 0, 110, "fill=white, " + THICK)
    q.circle(0, 0, d.N_OD / 2 - d.N_WALL, THIN)
    rp = d.P_OD / 2
    q.rect(-rp, RO - 3, rp, d.PORT_FACE - 22, "fill=cFill, " + THIN)
    q.rect(-142.5, d.PORT_FACE - 22, 142.5, d.PORT_FACE + 24, "fill=cFill, " + THIN)
    q.line((0, -RO * 0.84), (0, -RO), style="draw=c2, line width=1.4pt")
    q.leader(0, -RO, 90, -480, r"درز طولی $\mathrm{L1}$، $180^\circ$", "west")
    q.line((0, -440), (0, 520), style=CENTRE)
    q.line((-440, 0), (440, 0), style=CENTRE)
    q.text(0, 0, r"$\mathrm{N2}$")
    q.text(160, 480, r"$\mathrm{N3}\;0^\circ$", "anchor=south west")
    q.text(445, 0, r"$90^\circ$", "anchor=west")
    q.text(-445, 0, r"$270^\circ$", "anchor=east")
    s.heading(124, 155.5, "نمای بالا")
    s.heading(47, 155.5, "برش قائم در صفحه ۰ و ۱۸۰ درجه")
    rows = [("فشار طراحی", rf"${N(10 * d.PD)}\ \mathrm{{bar}}$ نسبی"), ("فشار آزمون آب", rf"${N(TEST)}\ \mathrm{{bar}}$ نسبی"),
            ("دمای طراحی", rf"${N(d.T_COLD)}$ تا $+{N(d.T_HOT)}\ ^\circ\mathrm C$"),
            ("حجم درونی", rf"${R['volume'] * 1000:.0f}\ \mathrm{{L}}$"), ("جنس ورق", r"$\mathrm{SA\text{-}516}$ رده ۷۰"),
            ("ضخامت اسمی", rf"${N(T)}\ \mathrm{{mm}}$"), ("اضافه ضخامت خوردگی", rf"${N(d.CA)}\ \mathrm{{mm}}$"),
            ("جرم فولاد", rf"${R['mass']['steel']:.0f}\ \mathrm{{kg}}$"),
            ("جرم در حال کار", rf"${R['mass']['total']:.0f}\ \mathrm{{kg}}$"),
            ("جرم در آزمون آب", rf"${R['mass']['test']:.0f}\ \mathrm{{kg}}$")]
    y = 84
    s.heading(125, y + 4, "داده‌های طراحی")
    for i, (a, c) in enumerate(rows):
        yy = y - 6 * i
        s.out.append(rf"  \draw[cRule, line width=0.4pt] (99mm,{yy}mm)--(151mm,{yy}mm);")
        s.label(150.5, yy - 3, a, "anchor=east")
        s.label(99.5, yy - 3, c, "anchor=west")
    s.bar(100, 10, 20, 800)
    s.write()


def sheet2():
    s = Sheet(2, "بدنه و عدسی", 172, "نوشته در کنار هر نما")
    v = s.view(5, 77, 118 - TL2 / 5)
    head(v, True)
    for g in (-1, 1):
        v.rect(g * RI, W2 - 45, g * RO, W2)
        v.poly([(g * (RI - 1), W2 - 2), (g * (RO + 1.5), W2 - 5), (g * (RO + 1.5), W2 + 5), (g * (RI - 1), W2 + 2)], WELD)
    v.line((0, TL2 - 95), (0, TL2 + 185), style=CENTRE)
    v.line((-RO - 20, TL2), (RO + 20, TL2), style=CENTRE)
    v.dimh(-RI, RI, W2 - 45, -4.5, dia(D))
    v.dimh(-d.N_OD / 2, d.N_OD / 2, TL2 + H + 4, 7, dia(d.N_OD))
    v.dimv(TL2, TL2 + H, 110, 0.001, rf"{N(H)}\ (+6,\,0)")
    v.dimv(W2, TL2, -RO, -6, rf"{N(SF)}\ (\pm3)")
    v.leader(-215, TL2 + 110, -230, TL2 + 172, rf"ورق ${N(d.HEAD_PLATE)}$، پس از شکل‌دهی دست‌کم ${N(T)}$", "south")
    v.leader(RO, W2, RO + 25, W2 - 25, r"$\mathrm{C2}$", "west")
    v.text(RI - 15, TL2 + 9, "خط مماس", "anchor=east")
    s.heading(77, 167, "عدسی بیضوی ۲ به ۱، برش قائم، مقیاس ۱ به ۵")
    s.label(77, 162, rf"قطر گرده پیش از شکل‌دهی: ${R['head_blank']:.0f}\ \mathrm{{mm}}$ (تقریبی؛ سازنده عدسی تعیین می‌کند)")
    q = s.view(20, 40, 12)
    lng, wid = R["blank"], W2 - W1
    q.rect(0, 0, lng, wid, "fill=cFill, " + THICK)
    q.dimh(0, lng, 0, -6.5, rf"{lng:.1f}\ (\pm2)")
    q.dimv(0, wid, 0, -9, rf"{N(wid)}\ (\pm2)")
    x, z, e, c = lng / 2, d.Z_PORT - W1, d.INSERT_SIZE / 2, d.INSERT_CORNER
    q.add(rf"\path[fill=white, draw=cInk, line width=0.7pt, rounded corners={c * q.k:.2f}mm] "
          rf"{q.p(x - e, z - e)} rectangle {q.p(x + e, z + e)};")
    q.circle(x, z, d.P_OD / 2, HIDDEN)
    q.line((x - e - 50, z), (x + e + 50, z), style=CENTRE)
    q.line((x, z - e - 50), (x, z + e + 330), style=CENTRE)
    q.dimh(x - e, x + e, z + e, 5, rf"{N(d.INSERT_SIZE)}\ (\pm2)")
    q.dimh(0, x, z + e, 13, f"{x:.0f}")
    q.dimv(0, z, x + e, 6, f"{z:.0f}")
    q.leader(x + e - 18, z + e - 18, x + e + 90, z + e + 60, rf"$R\,{N(c)}$", "west")
    q.leader(x + 60, z + 60, x + 420, z - 60, r"$\mathrm{N3}$", "west")
    q.text(300, 1220, "زاویه لبه‌ها: ۱۸۰ درجه", "anchor=west")
    q.text(lng * .87, 1010, "جهت خم", "")
    q.add(rf"\draw[flow] {q.p(lng * .76, 920)}--{q.p(lng * .97, 920)};")
    s.heading(77, 90, "ورق گسترده بدنه، نما از سطح درونی، مقیاس ۱ به ۲۰")
    s.write()


def face_view(s, x, y, dn, scale):
    out, k, _, _, hole, n = d.FLANGE[dn][:6]
    od, wall, _, raised = PIPE[dn]
    q = s.view(scale, x, y)
    q.circle(0, 0, out / 2, "fill=cFill, " + THICK)
    q.circle(0, 0, raised / 2, THIN)
    q.circle(0, 0, od / 2 - wall, "fill=white, " + THICK)
    q.circle(0, 0, k / 2, CENTRE)
    for i in range(n):
        a = math.radians(360 / n * (i + .5))
        q.circle(k / 2 * math.sin(a), k / 2 * math.cos(a), hole / 2, "fill=white, " + THICK)
    e = out / 2 + 15
    q.line((0, -e), (0, e), style=CENTRE)
    q.line((-e, 0), (e, 0), style=CENTRE)
    a = math.radians(180 / n)
    q.line((0, 0), (e * math.sin(a), e * math.cos(a)), style=THIN)
    q.text(e * math.sin(a), e * math.cos(a), r"$22.5^\circ$", "anchor=south west")


def sheet3():
    s = Sheet(3, "نازل‌ها و فلنج‌ها", 166, "نوشته در کنار هر نما")
    v = s.view(3, 46, 92 - 1630 / 3)
    head(v, True, far=112)
    nozzle(v, 100, crown(True), d.Z_N2)
    strainer(v, True)
    zc = TL2 + head_curve(RO, H + T, d.N_OD / 2, RO, 1)[0][1]
    for g in (-1, 1):
        r = g * d.N_OD / 2
        v.poly([(r, zc + 8), (r + g * 9, zc - 1), (r, crown(True))], WELD)
    v.line((0, 1510), (0, 1815), style=CENTRE)
    v.dimv(TL2 + CROWN, d.Z_N2, -112, -5)
    v.dimv(TOP_BALLS, TL2 + H, 46, 9)
    v.dimh(-d.N_OD / 2, d.N_OD / 2, d.Z_N2, 5, rf"{dia(d.N_OD)}\times{N(d.N_WALL)}")
    v.leader(62, zc + 3, 118, 1700, r"$\mathrm{N2}$")
    v.leader(-44, 1590, -62, 1580, "صافی", "east")
    v.text(0, 1555, "ته بدون سوراخ", "fill=white")
    s.heading(46, 161, r"نازل $\mathrm{N2}$ در مرکز عدسی، ۱ به ۳")
    s.label(46, 44, rf"نازل $\mathrm{{N1}}$ همین است، رو به پایین،")
    s.label(46, 38, rf"با صافی ${N(d.STRAINER_IN)}$ و ته سوراخ‌دار")
    f1, f3 = d.FLANGE[d.N_DN], d.FLANGE[d.P_DN]
    face_view(s, 118, 126, 100, 5)
    s.heading(118, 161, r"سطح فلنج $\mathrm{N1}$ و $\mathrm{N2}$، ۱ به ۵")
    s.label(116, 97, rf"قطر ${N(f1[0])}$، دایره پیچ ${N(f1[1])}$، ${f1[5]}$ سوراخ ${dia(f1[4])}$ ($\mathrm{{M16}}$)")
    u = s.view(5, 24, 43 - d.Z_PORT / 5)
    e = d.INSERT_SIZE / 2
    lo, hi, rp = d.Z_PORT - e, d.Z_PORT + e, d.P_OD / 2
    ri2, slope = RI + d.INSERT, 4 * (d.INSERT - T)
    for z0, g in ((lo, 1), (hi, -1)):
        u.rect(RI, z0 - g * 28, RO, z0)
        u.poly([(RI, z0), (RO, z0), (ri2, z0 + g * slope), (ri2, d.Z_PORT - g * rp), (RI, d.Z_PORT - g * rp)])
        u.poly([(RI - 1, z0 - 1.5), (RO + 1.5, z0 - 4), (RO + 1.5, z0 + 4), (RI - 1, z0 + 1.5)], WELD)
        u.poly([(RI, d.Z_PORT - g * rp), (ri2 + 8, d.Z_PORT - g * rp), (ri2, d.Z_PORT - g * (rp + 9))], WELD)
    nozzle(u, 150, RI, d.PORT_FACE, d.Z_PORT, side=True, blind=True)
    u.line((270, d.Z_PORT), (510, d.Z_PORT), style=CENTRE)
    u.dimh(ri2, d.PORT_FACE, d.Z_PORT - f3[0] / 2, -5)
    u.dimv(lo, hi, RI, -5)
    u.leader(ri2 + 3, d.Z_PORT + rp + 4, 345, 440, r"$\mathrm{N3}$")
    u.leader(RO, hi, 345, hi + 12, r"$\mathrm{P1}$")
    u.leader(306, 180, 345, 150, f"ورق {fa(N(d.INSERT))}")
    s.label(138, 60, rf"لوله ${dia(d.P_OD)}\times{N(d.P_WALL)}$", "")
    s.label(138, 54, f"فلنج {fa(f3[0])}، دایره پیچ {fa(f3[1])}", "")
    s.label(138, 48, rf"${f3[5]}$ سوراخ ${dia(f3[4])}$ ($\mathrm{{M20}}$)", "")
    s.label(138, 42, f"درپوش {fa(f3[2])}", "")
    s.heading(112, 90, r"دریچه $\mathrm{N3}$ در ورق میانی، ۱ به ۵")
    s.bar(18, 12, 3, 100)
    s.write()


def strainer_view(s, x, y, length, up):
    """Strainer 1:4 from the crown (y) to its end; the end of N1 (up) has holes and cloth, that of N2 is closed
    and its first row of holes lies at the level of the crown, so the tube is drawn a little further."""
    w, g = s.view(4, x, y), 1 if up else -1
    ro, ti = d.STRAINER_OD / 2, d.STRAINER_T
    back = 0 if up else 9
    for m in (-1, 1):
        w.rect(m * ro, -g * back, m * (ro - ti), g * length, STRAIN)
    w.rect(-ro, g * (length - ti), ro, g * length, STRAIN if up else GREY)
    dots, row = [], d.PITCH * math.sqrt(3) / 2
    first, rows = (10, int((length - 14 - d.HOLE / 2) / row) + 1) if up else (ROWS[2], 7)
    for j in range(rows):
        for i in range(-3, 4):
            q = (i + (j % 2) / 2) * d.PITCH
            if abs(q) < ro - ti - 6:
                dots.append(f"{w.p(q, g * (first + j * row))} circle ({d.HOLE / 2 * w.k:.2f}mm)")
    w.add(r"\path[fill=white, draw=c3!60!black, line width=0.3pt] " + " ".join(dots) + ";")
    cloth, c = "draw=c2, line width=0.6pt, dash pattern=on 1pt off 0.7pt", ro + 2.5
    if up:
        w.line((-c, 0), (-c, length + 2.5), (c, length + 2.5), (c, 0), style=cloth)
    else:
        w.line((-c, back), (-c, -length), style=cloth)
        w.line((c, back), (c, -length), style=cloth)
    w.dimv(0, g * length, ro, 6, rf"{N(length)}\ " + (r"(\pm3)" if up else r"(+3,\,0)"))


def sheet4():
    s = Sheet(4, "بستر و صافی‌ها", 162, "نوشته در کنار هر نما")
    lay = d.layers()
    v = s.view(10, 44, 38)
    filling(v, top=False)
    v.rect(-RO, W1, -RI, 600)
    v.rect(RI, W1, RO, 600)
    v.rect(-RI, lay[1][2], RI, 600, "fill=c1!12, draw=none")
    head(v, False)
    nozzle(v, 100, crown(False), d.Z_N1)
    strainer(v, False)
    v.line((0, -330), (0, 640), style=CENTRE)
    v.line((-RO - 40, 0), (RO + 40, 0), style=CENTRE)
    v.text(0, 400, r"زئولیت، دانه $1.2$ و بزرگ‌تر")
    v.text(0, 75, rf"آلومینا، دانه ${N(d.ALUMINA_BEAD)}$")
    v.text(-165, -55, rf"گلوله ${N(d.BALL_LOW)}$")
    v.dimv(0, lay[1][2], RO, 5)
    v.leader(35, -60, 330, -120, "صافی", "west")
    v.leader(57, -240, 330, -215, r"$\mathrm{N1}$", "west")
    v.line((-RO, 600), (RO, 600), style=THIN)
    s.heading(44, 157, "بالای مخزن، ۱ به ۱۰")
    s.heading(44, 105, "پایین مخزن، ۱ به ۱۰")
    u = s.view(10, 44, 133 - TL2 / 10)
    u.rect(-RI, 1310, RI, lay[2][2], f"fill={COLOUR[2]}, draw=none")
    filling(u, only=(3, 4))
    u.rect(-RO, 1310, -RI, W2)
    u.rect(RI, 1310, RO, W2)
    head(u, True)
    strainer(u, True, stub=H + 35)
    u.line((-RO - 40, TL2), (RO + 40, TL2), style=CENTRE)
    u.text(0, 1425, rf"گلوله ${N(d.BALL_TOP)}$")
    u.dimv(lay[3][1], TL2, RO, 5)
    u.dimv(TL2, TOP_BALLS, RO, 5)
    u.leader(-110, 1600, -250, 1645, "بدون گلوله", "south")
    u.leader(-200, 1330, -345, 1330, "زئولیت", "east")
    # both strainers 1:4, each in the direction in which it stands in its nozzle
    strainer_view(s, 97, 109, d.STRAINER_IN, True)
    strainer_view(s, 133, 109 + d.STRAINER_IN / 4, d.STRAINER_TOP, False)
    s.heading(97, 147, r"$\mathrm{N1}$، رو به بالا")
    s.heading(133, 147, r"$\mathrm{N2}$، رو به پایین")
    s.heading(116, 157, "دو صافی، بخش درون عدسی، ۱ به ۴")
    s.label(120, 95, rf"لوله ${dia(d.STRAINER_OD)}\times{N(d.STRAINER_T)}$؛ سوراخ ${dia(d.HOLE)}$ با گام ${N(d.PITCH)}$", "")
    s.label(120, 88, r"ته $\mathrm{N1}$ سوراخ‌دار، ته $\mathrm{N2}$ بدون سوراخ", "")
    s.label(120, 81, rf"توری (خط‌چین): روزنه ${d.MESH}$، سیم ${d.WIRE}$", "")
    s.label(120, 74, "میان دو فلنج بسته می‌شود و بیرون می‌آید", "")
    s.label(120, 67, rf"گلوله بالا پیش از صافی $\mathrm{{N2}}$، تا ارتفاع ${N(TOP_BALLS)}$", "")
    s.label(120, 60, rf"سوراخ‌های $\mathrm{{N2}}$: ${7}$ ردیف ${ROWS[0]}$تایی، از تراز مرکز عدسی", "")
    rows = [("بار طراحی روی گلوله‌ها", rf"${1000 * R['load']['load']:.1f}\ \mathrm{{kPa}}$")]
    kg = [m for _, _, m in R["fill"]]
    rows += [("گلوله بالا، ریخته‌شده", rf"${on_top():.0f}\ \mathrm{{kg}}$"), ("زئولیت", rf"${kg[2]:.0f}\ \mathrm{{kg}}$"),
             ("آلومینای فعال", rf"${kg[1]:.0f}\ \mathrm{{kg}}$"), ("گلوله پایین", rf"${kg[0]:.0f}\ \mathrm{{kg}}$")]
    for i, (a, c) in enumerate(rows):
        yy = 50 - 6 * i
        s.out.append(rf"  \draw[cRule, line width=0.4pt] (93mm,{yy}mm)--(150mm,{yy}mm);")
        s.label(149.5, yy - 3, a, "anchor=east")
        s.label(93.5, yy - 3, c, "anchor=west")
    s.bar(100, 5, 10, 400)
    s.write()


def sheet5():
    s = Sheet(5, "پایه استوانه‌ای", 136, "نوشته در کنار هر نما")
    v = s.view(10, 14, 27 - d.Z_BASE / 10)
    v.rect(RI, W1, RO, W1 + 60)
    head(v, False, sides=(1,))
    nozzle(v, 100, crown(False), d.Z_N1, sides=(1,))
    skirt(v, (1,))
    v.line((0, d.Z_BASE - 50), (0, 100), style=CENTRE)
    v.line((0, 0), (RO + 60, 0), style=CENTRE)
    r = d.SKIRT_HOLE / 2
    v.line(*[(r * math.sin(math.pi * i / 40), d.Z_HOLE + r * math.cos(math.pi * i / 40)) for i in range(41)], style=HIDDEN)
    v.text(75, d.Z_HOLE, rf"دریچه\\${dia(d.SKIRT_HOLE)}$", "align=center")
    v.dimv(d.Z_BASE, 0, d.BASE_OD / 2, 5)
    v.dimv(d.Z_BASE, d.Z_HOLE, RO, 3.5)
    v.dimh(0, RO, d.Z_BASE, -7, dia(2 * RO))
    v.dimh(0, d.BOLT_CIRCLE / 2, d.Z_BASE, -12, dia(d.BOLT_CIRCLE))
    v.dimh(0, d.BASE_OD / 2, d.Z_BASE, -17, dia(d.BASE_OD))
    v.poly([(RO, 0), (RO + 1, -10), (RO, d.Z_SKIRT - 5), (RO - 9, d.Z_SKIRT - 5), (RO - 2, -4)], WELD)
    v.leader(RO, -12, RO + 45, 45, r"$\mathrm{S1}$")
    s.heading(37, 131, "نیم‌برش قائم، ۱ به ۱۰")
    q = s.view(6, 80, 59)
    arc = lambda r, a1=0, a2=90, n=40: [(r * math.sin(math.radians(a1 + (a2 - a1) * i / n)),   # noqa: E731
                                         r * math.cos(math.radians(a1 + (a2 - a1) * i / n))) for i in range(n + 1)]
    q.poly(arc(d.BASE_OD / 2) + arc(d.BASE_ID / 2)[::-1], "fill=cFill, " + THICK)
    q.poly(arc(RO) + arc(RO - d.SKIRT)[::-1])
    q.line(*arc(d.BOLT_CIRCLE / 2), style=CENTRE)
    for ang in (22.5, 67.5):
        a = math.radians(ang)
        k = d.BOLT_CIRCLE / 2
        q.circle(k * math.sin(a), k * math.cos(a), 9, "fill=white, " + THICK)
        q.line((0, 0), (410 * math.sin(a), 410 * math.cos(a)), style=CENTRE)
    q.line((0, 0), (0, 410), style=CENTRE)
    q.line((0, 0), (410, 0), style=CENTRE)
    q.text(45, 160, r"$22.5^\circ$", "fill=white")
    q.text(135, 25, r"$8$ سوراخ $\dia\,18$", "")
    s.heading(116, 131, "یک‌چهارم صفحه پایه، ۱ به ۶")
    b = s.view(2, 106 - RO / 2, 18 - d.Z_BASE / 2)
    zb, tb = d.Z_BASE, d.BASE_T
    b.rect(RO - 58, zb, d.BASE_OD / 2, zb + tb)
    b.rect(RO - 6, zb + tb, RO, zb + 62)
    for x1, g in ((RO, 1), (RO - 6, -1)):
        b.poly([(x1, zb + tb), (x1 + 6 * g, zb + tb), (x1, zb + tb + 6)], WELD)
    b.rect(RO - 58, zb - 18, d.BASE_OD / 2 + 8, zb, "fill=cGridline, draw=none")
    k = d.BOLT_CIRCLE / 2
    b.rect(k - 8, zb - 18, k + 8, zb + 44, "fill=c4!25, draw=c4!80!black, line width=0.3pt")
    b.rect(k - 12, zb + tb + 3, k + 12, zb + tb + 16, "fill=c4!45, draw=c4!80!black, line width=0.3pt")
    b.rect(k - 15, zb + tb, k + 15, zb + tb + 3, "fill=c4!25, draw=c4!80!black, line width=0.3pt")
    b.dimh(RO, k, zb, -12)
    b.dimv(zb, zb + tb, RO - 58, -4)
    b.leader(RO - 3, zb + 54, RO - 24, zb + 54, "پایه ۶", "east")
    b.leader(k + 3, zb + 40, k + 14, zb + 58, "پیچ مهاری $\\mathrm{M16}$", "south")
    b.leader(RO - 9, zb + tb + 2, RO - 24, zb + 36, r"$\mathrm{S2}$", "east")
    b.text(RO - 28, zb - 9, "گروت و پی", "")
    s.heading(116, 53, "پایین پایه، ۱ به ۲")
    s.write()


def sheet6():
    s = Sheet(6, "نقشه جوش", 158, "نوشته در کنار هر نما")
    v = s.view(20, 40, 52)
    elevation(v, bed=False)
    for z in (W1, W2):
        for g in (-1, 1):
            v.rect(g * (RI - 7), z - 9, g * (RO + 7), z + 9, WELD)
    v.line((-RI + 25, W1), (-RI + 25, W2), style="draw=c2, line width=1.2pt")
    e = d.INSERT_SIZE / 2
    for z in (d.Z_PORT - e, d.Z_PORT + e):
        v.rect(RI - 7, z - 9, RO + 7, z + 9, WELD)
    b = lambda n, a, c: v.balloon(*a, *c, rf"$\mathrm{{{n}}}$")   # noqa: E731
    b("L1", (-RI + 25, 800), (-560, 800))
    b("C1", (-RO, W1), (-560, 200))
    b("C2", (-RO, W2), (-560, W2 + 60))
    b("P1", (RO, d.Z_PORT + e), (560, 800))
    b("N1", (-59, -156), (-560, -330))
    b("N2", (-59, 1656), (-330, 1800))
    b("N3", (RO + 8, d.Z_PORT + 88), (590, 560))
    b("F1", (57, d.Z_N1 + 52), (560, -180))
    b("F2", (57, d.Z_N2 - 52), (400, 1790))
    b("F3", (d.PORT_FACE - 55, d.Z_PORT - 84), (560, 60))
    b("S1", (-RO, -15), (-560, -100))
    b("S2", (-RO, d.Z_BASE + 18), (-560, -640))
    s.heading(42, 153, "جای جوش‌ها، ۱ به ۲۰")
    t, g, f = T, d.GAP, d.FACE
    q = s.view(1 / 3, 112, 114)
    half = math.radians(d.ANGLE / 2)
    w = g / 2 + (t - f) * math.tan(half)
    for m in (-1, 1):
        q.poly([(m * g / 2, 0), (m * g / 2, f), (m * w, t), (m * 11, t), (m * 11, 0)], GREY)
    q.dimh(-g / 2, g / 2, 0, -5)
    q.dimv(0, f, -11, -3.5)
    q.dimv(0, t, 11, 4)
    for m in (-1, 1):
        q.line((m * w, t), (m * (w + 3 * math.tan(half)), t + 3), style=THIN)
    q.text(0, 10.4, r"$60^\circ$")
    s.heading(112, 153, r"جوش لب‌به‌لب $\mathrm{L1,\,C1,\,C2,\,P1}$، ۳ به ۱")
    s.label(112, 103, r"نفوذ کامل؛ $\mathrm{C2}$ فقط از بیرون، با آرگون در پشت ریشه")
    n = s.view(0.8, 104, 58)
    n.rect(-8.56, -5, 0, 26, GREY)
    n.poly([(3, 0), (24, 0), (24, 8), (11, 8)], GREY)
    n.poly([(0, 0), (3, 0), (11, 8), (8, 8.6), (0, 16)], DEEP)
    n.dimv(0, 8, 24, 5, "8")
    n.dimv(8, 16, -8.56, -5, "8")
    n.dimh(0, 3, 0, -5, "3")
    n.text(12, 12.5, r"$45^\circ$", "anchor=west")
    n.leader(-4, 23, -14, 23, "نازل", "east")
    n.leader(20, 4, 17, 18, "عدسی یا ورق میانی", "south")
    s.label(112, 95, r"\textbf{جوش نازل $\mathrm{N1}$ تا $\mathrm{N3}$، ۱٫۲۵ به ۱}")
    # skirt to head: the outer corner of the skirt is at Z_SKIRT, its edge follows the head with a gap of 2
    k = s.view(1.5, 90, 24)
    lift, ts = 20, d.SKIRT
    c = lambda x, z: (x - RO, lift - z)                                          # noqa: E731
    out, inn = head_curve(RO, H + T, RO - 8, RO, 20), head_curve(RI, H, RI - 6, RI, 20)
    k.poly([c(x, z) for x, z in out] + [c(RO, -8), c(RI, -8)] + [c(x, z) for x, z in reversed(inn)], GREY)
    deep = head_curve(RO, H + T, RO - ts, RO, 1)[0][1]
    k.poly([(-ts, lift - 48), (0, lift - 48), (0, lift + d.Z_SKIRT), (-ts, lift - deep - 2)], GREY)
    k.poly([(-ts, lift - deep - 2), (0, lift + d.Z_SKIRT), (1.2, lift - 8), (0, lift - 2)]
           + [c(x, z) for x, z in reversed(head_curve(RO, H + T, RO - ts, RO - 0.05, 16))], DEEP)
    k.leader(-1.5, lift - 13, 5, lift - 4, r"$\mathrm{S1}$")
    k.leader(-2, lift - 42, 5, lift - 38, "پایه ۶")
    k.leader(-7, lift - 10, -14, lift - 10, "عدسی", "east")
    s.label(88, 47, r"\textbf{$\mathrm{S1}$، ۱ به ۱٫۵}")
    m = s.view(1, 128, 14)
    m.rect(-6, 6, 0, 26, GREY)
    m.rect(-20, -10, 18, 6, GREY)
    m.poly([(0, 6), (6, 6), (0, 12)], DEEP)
    m.poly([(-6, 6), (-12, 6), (-6, 12)], DEEP)
    m.leader(2, 8, 9, 20, "ساق ۶", "west")
    s.label(128, 47, r"\textbf{$\mathrm{S2}$، ۱ به ۱}")
    s.write()


def sheet7():
    s = Sheet(7, "پلاک مشخصات", 98, "۱ به ۱")
    o = s.out
    o.append(r"  \draw[cInk, line width=1pt, rounded corners=2mm, fill=cFill] (17mm,8mm) rectangle (137mm,86mm);")
    for x, y in ((21, 12), (133, 12), (21, 82), (133, 82)):
        o.append(rf"  \draw[cInk, line width=0.5pt, fill=white] ({x}mm,{y}mm) circle (1.6mm);")
    rows = [("سازنده و نشانی", r"\textbf{نمونه آموزشی}"), ("شماره سریال، سال ساخت", r"$\cdots\ /\ \cdots$"),
            (r"بیشترین فشار مجاز، $P_S$", rf"${N(10 * d.PD)}\ \mathrm{{bar}}$ نسبی"),
            (r"کمترین و بیشترین دمای مجاز", rf"${N(d.T_COLD)}\ /\ +{N(d.T_HOT)}\ ^\circ\mathrm C$"),
            ("حجم", rf"${R['volume'] * 1000:.0f}\ \mathrm{{L}}$"),
            (r"فشار آزمون آب و تاریخ", rf"${N(TEST)}\ \mathrm{{bar}}$ نسبی، $\cdots$"),
            ("ماده درون مخزن و گروه آن", "هوا و گاز غنی از اکسیژن؛ گروه: طراح"),
            ("جرم خالی", rf"${R['mass']['steel']:.0f}\ \mathrm{{kg}}$"),
            ("کد ساخت و نشان بازرس", r"پس از ارزیابی نهاد صلاحیت‌دار")]
    for i, (a, b) in enumerate(rows):
        y = 78 - 7.7 * i
        s.label(128, y, a, "anchor=east")
        s.label(26, y, b, "anchor=west")
        if i:
            o.append(rf"  \draw[cRule, line width=0.4pt] (25mm,{y + 3.85}mm)--(129mm,{y + 3.85}mm);")
    s.label(77, 92.5, "پلاک روی قابی بسته می‌شود که به پایه استوانه‌ای جوش شده است، نه به دیواره تحت فشار", "")
    s.label(77, 3.8, r"$120\times78$؛ چهار سوراخ $\dia\,3.2$", "")
    s.write()


if __name__ == "__main__":
    for job in (sheet1, sheet2, sheet3, sheet4, sheet5, sheet6, sheet7):
        job()
    print("7 sheets written")
