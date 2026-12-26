"""Chapter 8, all lessons: from the size of a ring to the ratio of two loadings.

    python companion/ch08/zeolite_forces.py

Lengths in nm, energies in kJ/mol, unless a name says otherwise.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import ROOT, load_constants, publish, write_output  # noqa: E402

VALUES = load_constants()                    # read once: used in loops


def constant(name):
    return VALUES[name]["value"]


# ---- exact SI values and atomic masses (IUPAC, rounded) ------------------------
KC = 8.9875517923e9                          # Coulomb constant, N m2/C2
E0 = 1.602176634e-19                         # elementary charge, C
NA = 6.02214076e23
DEBYE = 3.33564e-30                          # C m
R = constant("gas_constant")
T0 = 296.15
MASS = {"Li": 6.94, "Na": 22.99, "K": 39.10, "Ca": 40.08, "Al": 26.98, "Si": 28.085, "O": 15.999}
WATER = 18.015
NM = 1e-9
TO_KJ = NA / 1000                            # J per molecule -> kJ/mol

ION = {"Li": constant("ionic_radius_lithium"), "Na": constant("ionic_radius_sodium"),
       "K": constant("ionic_radius_potassium")}
QUAD = {"N2": constant("quadrupole_n2"), "O2": constant("quadrupole_o2")}
POL = {"N2": constant("polarizability_volume_n2"), "O2": constant("polarizability_volume_o2"),
       "Ar": constant("polarizability_volume_ar")}
SIZE = {"N2": constant("kinetic_diameter_n2"), "O2": constant("kinetic_diameter_o2")}
ANISO = {"N2": constant("polarizability_anisotropy_n2"), "O2": constant("polarizability_anisotropy_o2")}
MU_W = constant("dipole_water") * DEBYE


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


# ---- lesson a: free diameter of a ring -----------------------------------------
def oxygen_spacing(bond=None):
    """Distance of two oxygen atoms of one tetrahedron."""
    return (bond or constant("silicon_oxygen_bond")) * math.sqrt(8 / 3)


def ring_window(n):
    """Free diameter of a flat regular ring of n oxygen atoms."""
    return oxygen_spacing() / math.sin(math.pi / n) - 2 * constant("framework_oxygen_radius")


# ---- lesson b: two frameworks from one cage ------------------------------------
LTA_EDGES = 1 + 2 * math.sqrt(2)             # cell edge / edge of the cage
FAU_EDGES = 4 * (1 + math.sqrt(6)) / math.sqrt(3)


# ---- lesson c: cations and density -----------------------------------------------
def cell_mass(cation, n_al, n_t=192, charge=1):
    """Molar mass of one unit cell (g/mol): cations / charge, Al, Si, two O per T."""
    return n_al / charge * MASS[cation] + n_al * MASS["Al"] + (n_t - n_al) * MASS["Si"] + 2 * n_t * MASS["O"]


def crystal_density(mass, edge):
    """g/cm3 from the molar mass of the cell and its edge in nm."""
    return mass / NA / (edge * 1e-7)**3


# ---- lessons d to f: energies ------------------------------------------------------
# [start: energy]
def cation_energy(gas, cation, back=None):
    """Quadrupole and induction energy (kJ/mol) of a molecule that touches a cation,
    axis towards it. back: distance (nm) of the balancing negative charge behind it."""
    r = (ION[cation] + SIZE[gas] / 2) * NM
    g3, g2 = 1.0, 1.0                        # what the framework leaves of 1/r3 and 1/r2
    if back is not None:
        ratio = r / (r + back * NM)
        g3, g2 = 1 - ratio**3, 1 - ratio**2
    quad = KC * E0 * QUAD[gas] / r**3 * g3
    induced = -0.5 * KC * E0**2 * POL[gas] * NM**3 / r**4 * g2**2
    return quad * TO_KJ, induced * TO_KJ
# [end: energy]


def along_axis(gas, cation, back=None):
    """The same two parts with the polarizability along the axis, beta + 2/3 of the anisotropy."""
    q, i = cation_energy(gas, cation, back)
    return q, i * (1 + 2 / 3 * ANISO[gas] / POL[gas])


def exact_three_charges(charge, d, r):
    """Energy (J) of charges -q, +2q, -q at -d, 0, d in line with an ion at distance r."""
    return KC * E0 * charge * (2 / r - 1 / (r - d) - 1 / (r + d))


def water_energy(cation):
    """Energy (kJ/mol) of the dipole of water in the field of a bare cation."""
    r = (ION[cation] + constant("water_radius")) * NM
    return -KC * E0 * MU_W / r**2 * TO_KJ


# ---- lesson h: cost of orientation ----------------------------------------------
def orientation(a, n=20000):
    """a = depth of the quadrupole energy / RT. Mean of exp(-U/RT) over all directions,
    divided by its value for the best direction; and the mean energy / RT above the best."""
    total = weighted = 0.0
    for i in range(n):
        x = (i + 0.5) / n
        rise = 1.5 * a * (1 - x * x)
        w = math.exp(-rise)
        total += w
        weighted += rise * w
    return total / n, weighted / total


# ---- lesson g: published loadings of Li,Na-X against the lithium content --------
# US 4,859,217, Table I: N2, 700 torr, 23 C, % by mass; Si/Al 1.25, 86 Al per cell
CHAO_NA = 1.24                               # the sodium form without lithium, same table
CHAO = [(72, .88), (80, .99), (81, 1.05), (83, 1.35), (85, 1.46), (86, 1.37), (86, 1.72), (90, 1.80),
        (93, 2.22), (94, 2.31), (94, 2.56), (96, 2.53), (96, 2.31), (96, 2.40), (97, 2.68), (98, 2.62),
        (100, 2.73)]
# US 5,258,058, Table III: Li/Al, N2 at 1 atm and 23 C (mmol/g), N2/O2 selectivity
COE = [(0.0, 0.47, 3.6), (0.70, 0.49, 4.0), (0.80, 0.91, 6.9)]
# yang2001, Fig. 4: water molecules per cell, gas per cell at 100 kPa, 298 K; read from
# the marker positions in the PDF (error about 0.3 molecule of N2, 0.03 of O2)
WET_N2 = [(0, 17.4), (9.5, 14.9), (13.1, 6.3), (31, 1.5), (34, 1.8), (40, 1.6), (189, 0.2), (265, 0.1)]
WET_O2 = [(0, 2.45), (14, 1.71), (35, 1.39), (41, 1.26), (190, 0.34), (266, 0.31)]


def line_fit(points):
    n = len(points)
    mx, my = sum(p[0] for p in points) / n, sum(p[1] for p in points) / n
    s = sum((x - mx) * (y - my) for x, y in points) / sum((x - mx)**2 for x, _ in points)
    return s, my - s * mx


def outer_lithium(n_al, x):
    """Lithium ions per cell at sites III when lithium fills the 64 hidden places first."""
    return max(0.0, n_al * x - 64)


def table(name, header, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.5g}" for v in row] for row in rows])


def main():
    rt = R * T0 / 1000
    # a
    save("a_window", [
        f"O-O distance {oxygen_spacing():.4f} nm",
        *[f"ring of {n:2d}: centres {oxygen_spacing() / math.sin(math.pi / n):.3f}, free {ring_window(n):.3f} nm"
          for n in (4, 6, 8, 12)],
        f"N2 / O2 diameter {SIZE['N2'] / SIZE['O2']:.3f}"])
    # b
    s = constant("lta_cell_edge") / LTA_EDGES
    fau = s * FAU_EDGES
    save("b_frames", [
        f"cell / cage edge: LTA {LTA_EDGES:.4f}, FAU {FAU_EDGES:.4f}",
        f"cage edge from LTA: {s:.4f} nm; FAU cell from it {fau:.3f} nm",
        f"  database {constant('fau_cell_edge')}: {100 * (fau / constant('fau_cell_edge') - 1):+.1f} %;"
        f" Li-X {constant('lix_cell_edge')}: {100 * (fau / constant('lix_cell_edge') - 1):+.1f} %",
        f"T atoms per nm3: LTA {24 / constant('lta_cell_edge')**3:.1f}, Li-X {192 / constant('lix_cell_edge')**3:.1f}",
        f"  void against quartz (27 per nm3): {1 - 24 / constant('lta_cell_edge')**3 / 27:.2f},"
        f" {1 - 192 / constant('lix_cell_edge')**3 / 27:.2f}",
        f"with the real dry sodium form of A {constant('lta_sodium_dry_cell_edge')}: FAU"
        f" {constant('lta_sodium_dry_cell_edge') / LTA_EDGES * FAU_EDGES:.3f} nm,"
        f" {100 * (constant('lta_sodium_dry_cell_edge') / LTA_EDGES * FAU_EDGES / constant('lix_cell_edge') - 1):+.1f} % of Li-X",
        f"T-O-T angle from the cage edge, bond {constant('silicon_oxygen_bond')}:"
        f" {2 * math.degrees(math.asin(s / 2 / constant('silicon_oxygen_bond'))):.0f} deg"])
    # c
    m_ls, a_li = cell_mass("Li", 96), constant("lix_cell_edge")
    rho_c = crystal_density(m_ls, a_li)
    one_site = 32 / m_ls * 1000
    qmax = constant("lilsx_saturation")
    save("c_cations", [
        f"Li96Al96Si96O384: {m_ls:.0f} g/mol; Na form {cell_mass('Na', 96):.0f} g/mol",
        f"cations per gram: Li {96 / m_ls * 1000:.3f}, Na {96 / cell_mass('Na', 96) * 1000:.3f} mmol/g",
        f"lithium by mass {100 * 96 * MASS['Li'] / m_ls:.1f} %",
        f"crystal density with the Li-X edge: {rho_c:.3f} g/cm3",
        f"cations per N2 at saturation: {96 / m_ls * 1000 / qmax:.2f}",
        f"one N2 at each of 32 sites: {one_site:.3f} mmol/g; measured {qmax} = {100 * qmax / one_site:.0f} %",
        f"Li86 (Si/Al {106 / 86:.2f}): {cell_mass('Li', 86):.0f} g/mol, {86 / cell_mass('Li', 86) * 1000:.2f} mmol/g",
        "no Al-O-Al: Al at most 1 in 2 T"])
    # d
    beta = POL["N2"] / POL["O2"]
    r_o = constant("framework_oxygen_radius")
    near = ((SIZE["O2"] / 2 + r_o) / (SIZE["N2"] / 2 + r_o))**6
    i_n, i_o, i_z = constant("ionization_energy_n2"), constant("ionization_energy_o2"), 13.6
    lond = i_n / (i_n + i_z) / (i_o / (i_o + i_z))
    save("d_dispersion", [
        f"polarizability ratio N2/O2 {beta:.3f}; distance factor {near:.3f}; product {beta * near:.3f}",
        f"ionization factor with 13.6 eV for the solid {lond:.3f}; product {beta * near * lond:.3f}",
        f"distances N2 {SIZE['N2'] / 2 + r_o:.4f}, O2 {SIZE['O2'] / 2 + r_o:.4f} nm",
        f"x 2 in distance: 1/{2**6}; wall 1/{2**3}",
        f"two N2 at 0.40 nm, C6 = 3/4 I beta^2: "
        f"{0.75 * i_n * POL['N2']**2 / 0.4**6 * E0 * TO_KJ:.2f} kJ/mol"])
    # e
    d = 0.055e-9
    q3 = 0.405 * E0
    r = (ION["Li"] + SIZE["N2"] / 2) * NM
    ex, ap = exact_three_charges(q3, d, r) * TO_KJ, KC * E0 * (-2 * q3 * d * d) / r**3 * TO_KJ
    save("e_quadrupole", [
        f"three charges -0.405, +0.810, -0.405 e at 0.055 nm: {-2 * q3 * d * d * 1e40:.2f}e-40 C m2",
        f"at r = {r * 1e9:.3f} nm in line: exact {ex:.1f}, leading term {ap:.1f} kJ/mol ({100 * (ex / ap - 1):+.1f} %)",
        f"charge for the measured value {QUAD['N2']}: {-QUAD['N2'] / 2 / d**2 / E0:.3f} e;"
        f" O2 with 0.060 nm: {-QUAD['O2'] / 2 / 0.06e-9**2 / E0:.3f} e",
        f"ratio of the moments {QUAD['N2'] / QUAD['O2']:.2f}; second table"
        f" {1.52 / 0.39:.1f}; model of the DOE report {1.2 / 0.4:.1f}",
        f"side-on is -1/2 of end-on; zero at {math.degrees(math.acos(1 / math.sqrt(3))):.1f} deg"])
    # f
    lines = ["free cation: r, quadrupole, induction, sum (kJ/mol)"]
    for ion in ("Li", "Na", "K"):
        for gas in ("N2", "O2"):
            q, i = cation_energy(gas, ion)
            lines.append(f"{ion:2s} {gas} r {ION[ion] + SIZE[gas] / 2:.3f}: {q:6.1f} {i:6.1f} {q + i:6.1f}")
    lines.append(f"measured Na+ N2: {constant('bond_na_n2')} kJ/mol")
    for back in (0.15, 0.20, 0.25):
        lines.append(f"negative charge {back:.2f} nm behind:")
        for ion in ("Li", "Na", "K"):
            a, b = cation_energy("N2", ion, back), cation_energy("O2", ion, back)
            lines.append(f"  {ion:2s} N2 {a[0]:6.1f}{a[1]:6.1f} = {sum(a):6.1f}; O2 {b[0]:6.1f}{b[1]:6.1f}"
                         f" = {sum(b):6.1f}; difference {sum(b) - sum(a):5.1f}")
    hn, ho = constant("lilsx_n2_heat") / 1000, constant("lilsx_o2_heat") / 1000
    lines.append(f"heats measured {hn:.1f} and {ho:.1f}: difference {hn - ho:.2f} kJ/mol")
    rt = R * T0 / 1000
    lines.append(f"  -U from the heats, Q - RT: {hn - rt:.1f} and {ho - rt:.1f}; second laboratory:"
                 f" difference {constant('lilsx_second_heat_difference'):.1f}")
    free = constant("bond_na_n2") - rt
    lines.append(f"  free Na+ and N2: heat - RT = {free:.1f}, model {-sum(cation_energy('N2', 'Na')):.1f}:"
                 f" {100 * (-sum(cation_energy('N2', 'Na')) / free - 1):+.0f} %")
    lines.append("polarizability along the axis, negative charge 0.20 nm behind:")
    for gas in ("N2", "O2"):
        lines.append(f"  {gas} beta {1000 * POL[gas]:.3f} -> {1000 * (POL[gas] + 2 / 3 * ANISO[gas]):.3f}e-3 nm3")
    for ion in ("Li", "Na", "K"):
        a, b = along_axis("N2", ion, .2), along_axis("O2", ion, .2)
        lines.append(f"  {ion:2s} N2 {a[0]:6.1f}{a[1]:6.1f} = {sum(a):6.1f}; O2 {b[0]:6.1f}{b[1]:6.1f}"
                     f" = {sum(b):6.1f}; difference {sum(b) - sum(a):5.1f}")
    lines.append(f"  free Na+ and N2: {sum(along_axis('N2', 'Na')):.1f}")
    a, b = cation_energy("N2", "Li", .2), cation_energy("O2", "Li", .2)
    q2 = b[0] * constant("quadrupole_o2_second_source") / QUAD["O2"]
    lines.append(f"Li, second value of the O2 moment: O2 {q2:.1f}, difference {q2 + b[1] - sum(a):.1f}")
    rr = (ION["Li"] + SIZE["N2"] / 2) / (ION["Li"] + SIZE["N2"] / 2 + .2)
    lines.append(f"Li N2: ratio r/(r+s) {rr:.4f}; left of 1/r3 {1 - rr**3:.3f}, of 1/r2 {1 - rr**2:.3f}")
    rr = (ION["Li"] + SIZE["O2"] / 2) / (ION["Li"] + SIZE["O2"] / 2 + .2)
    lines.append(f"Li O2: ratio r/(r+s) {rr:.4f}; left of 1/r3 {1 - rr**3:.3f}, of 1/r2 {1 - rr**2:.3f}")
    save("f_cation", lines)
    # g
    pts = [(86 * x / 100, y) for x, y in CHAO]
    above = [p for p in pts if p[0] > 68]
    sl, ic = line_fit(above)
    base = CHAO[0][1]
    n3 = [(p[0] - 64, p[1] - base) for p in above]
    sl0 = sum(a * b for a, b in n3) / sum(a * a for a, _ in n3)
    mol = sl0 / 100 / 28.0134 * cell_mass("Li", 86)
    n1 = [(p[0] - 64, p[1] - CHAO_NA) for p in above]
    sl1 = sum(a * b for a, b in n1) / sum(a * a for a, _ in n1)
    per = cell_mass("Li", 86) / 100 / 28.0134 / .8
    b = affinity("N2", T0)
    p = 700 / 760
    save("g_sites", [
        "Li/Al  Li per cell  at III  N2 (% by mass)",
        *[f"{x:4d} {86 * x / 100:8.1f} {outer_lithium(86, x / 100):8.1f} {y:8.2f}" for x, y in CHAO],
        f"free straight line above 68 Li: slope {sl:.4f} % per Li; meets {base} % at {(base - ic) / sl:.1f} Li",
        f"  = {100 * (base - ic) / sl / 86:.0f} % of the cations; counted {64 / 86:.3f}, Si/Al = 1: {64 / 96:.3f}",
        f"line from 64 Li, {base} %: slope {sl0:.4f} % per Li = {mol:.2f} N2 per Li at III, pellet",
        f"  per crystal if none of the 20 % clay was converted {mol / .8:.2f}; Langmuir at {p:.3f} atm, b {b:.3f}: {b * p / (1 + b * p):.2f}",
        f"  free line: {.8 * sl * per:.2f} N2 per Li, all clay converted; {sl * per:.2f}, none converted",
        f"sodium form {CHAO_NA} %: free line meets it at {(CHAO_NA - ic) / sl:.1f} Li; from (64, {CHAO_NA}):"
        f" slope {sl1:.4f}, {.8 * sl1 * per:.2f} or {sl1 * per:.2f} N2 per Li",
        f"straight line of the opening: 3.6 + 0.70 x (10.9 - 3.6) = {3.6 + .7 * 7.3:.1f}",
        f"Yang: 17.4 N2 on 32 = {17.4 / 32:.2f}; Langmuir at 100 kPa, 298 K: "
        f"{(lambda u: u / (1 + u))(affinity('N2', 298.15) / 1.01325):.2f}; {17.4 / m_ls * 1000:.2f} mmol/g",
        f"Li-LSX sites III at x = 0.8: {outer_lithium(96, .8):.1f}, 0.7: {outer_lithium(96, .7):.1f}"])
    # h
    alpha = b / affinity("O2", T0)
    pre = constant("lilsx_n2_b0") / constant("lilsx_o2_b0")
    lines = [f"RT {rt:.3f} kJ/mol; exp({hn - ho:.3f}/{rt:.3f}) = {math.exp((hn - ho) / rt):.1f}; prefactors {pre:.4f};"
             f" product {alpha:.2f}"]
    for back in (None, .2):
        f, up = {}, {}
        for gas in ("N2", "O2"):
            depth = -cation_energy(gas, "Li", back)[0]
            f[gas], up[gas] = orientation(depth / rt)
            lines.append(f"back {back}: {gas} depth {depth:.1f} kJ/mol = {depth / rt:.2f} RT; fraction {f[gas]:.4f};"
                         f" 1/(3a) {rt / 3 / depth:.4f}; mean energy above best {up[gas] * rt:.2f} kJ/mol")
        lines.append(f"  ratio of fractions {f['N2'] / f['O2']:.3f}")
    lines += [f"pure loadings at 1 atm: 11.29 x (1 + b_O p)/(1 + b_N p) = "
              f"{alpha * (1 + affinity('O2', T0)) / (1 + b):.1f}; at 100 kPa, 298 K "
              f"{affinity('N2', 298.15) / affinity('O2', 298.15) * (1 + affinity('O2', 298.15) / 1.01325) / (1 + affinity('N2', 298.15) / 1.01325):.1f}"]
    lines += [f"depth 1 RT .. fraction {orientation(1.0)[0]:.3f}",
              f"angle at which 1 RT is lost, N2 behind framework: "
              f"{math.degrees(math.asin(math.sqrt(rt / 1.5 / -cation_energy('N2', 'Li', .2)[0]))):.0f} deg",
              f"selectivity 3.6 -> 11.3 is RT ln = {rt * math.log(alpha / 3.6):.2f} kJ/mol",
              f"ln 11.3 x RT = {rt * math.log(alpha):.2f} kJ/mol",
              *[f"{c} C: {affinity('N2', c + 273.15) / affinity('O2', c + 273.15):.1f}" for c in (-20, 0, 23, 43)]]
    save("h_ratio", lines)
    # i
    lines = [f"{ion}+ water: r {ION[ion] + constant('water_radius'):.3f} nm, {-water_energy(ion):.0f} kJ/mol" for ion in ION]
    yw, yd = constant("wet_water_20c_7bar"), constant("dried_air_water")
    q_w = one_site
    lines += [f"measured Na+ water {constant('bond_na_h2o')} kJ/mol",
              f"32 water per cell = {q_w:.3f} mmol/g = {100 * 32 * WATER / m_ls:.2f} % by mass; 366 = {100 * 366 * WATER / m_ls:.0f} %",
              "water  N2 measured  N2 (one water stops one site)",
              *[f"{w:5.1f} {v:6.1f} {max(0, 17.4 * (1 - w / 32)):8.1f}" for w, v in WET_N2],
              f"N2/O2 pure, dry: {17.4 / 2.45:.1f}; about 32 to 35 water: {1.6 / 1.39:.1f}",
              f"cycles to 2.65 mmol/g, 1.1 mmol/g air a cycle: wet {q_w / 1.1 / yw:.0f}, dried {q_w / 1.1 / yd:.0f}",
              f"  with 60 s cycles: {q_w / 1.1 / yw / 60:.0f} h, {q_w / 1.1 / yd / 1440:.0f} days"]
    save("i_water", lines)
    # j
    rp, ep, eb = constant("lilsx_pellet_density"), constant("lilsx_pellet_void_fraction"), constant("lilsx_bed_void_fraction")
    rs = rp / (1 - ep)
    et = eb + (1 - eb) * ep
    q5 = qmax * b * 5 / (1 + 5 * b)
    gas = et * 5 * 101325 / (R * T0)
    clay = 2600.0

    def binder(e):
        return (1 / rho_c / 1000 - (1 - e) / rp) / (1 / rho_c / 1000 - 1 / clay)
    save("j_pellet", [
        f"solid of the pellet {rs:.0f} kg/m3; crystal {1000 * rho_c:.0f}",
        f"bed density {(1 - eb) * rp:.0f} kg/m3; void of the bed in all {et:.3f}",
        f"N2 at 5 atm in 1 m3 of bed: on the zeolite {(1 - eb) * rp * q5:.0f}, in the gas {gas:.0f} mol,"
        f" empty vessel {gas / et:.0f}",
        f"binder from q_max: {100 * (1 - qmax / one_site):.0f} %; from the density (binder 2600): {100 * binder(ep):.0f} %"
        f" (void 0.27: {100 * binder(.27):.0f} %)",
        f"time ratio, lengths 1 mm and 1 um, same diffusivity: {(1e-3 / 1e-6)**2:.0e}"])
    # examples and exercises
    m5a = 5 * MASS["Ca"] + 2 * MASS["Na"] + 12 * (MASS["Al"] + MASS["Si"]) + 48 * MASS["O"]
    q, i = cation_energy("N2", "K")
    qo, io = cation_energy("O2", "K")
    mass_bed = 180.0
    c = cation_energy("N2", "Na")
    arq = -0.5 * KC * E0**2 * POL["Ar"] * NM**3 / ((ION["Na"] + constant("kinetic_diameter_ar") / 2) * NM)**4 * TO_KJ
    save("m_examples", [
        f"1: Ca5Na2: {m5a:.0f} g/mol; cations {7 / m5a * 1000:.2f} mmol/g; density with a {constant('lta_sodium_dry_cell_edge')} nm: {crystal_density(m5a, constant('lta_sodium_dry_cell_edge')):.2f}",
        "   cations in 8-rings: 12 - x cations in the cell, 8 six-rings: open for x >= 4",
        f"2: K+ N2 {q:.1f} {i:.1f} = {q + i:.1f}; O2 {qo:.1f} {io:.1f} = {qo + io:.1f}; difference {qo + io - q - i:.1f}",
        f"   K+ r {ION['K'] + .182:.3f} and {ION['K'] + .173:.3f}",
        f"3: {mass_bed:.0f} kg, half of 2.65 mmol/g: {mass_bed * one_site / 2:.0f} mol = {mass_bed * one_site / 2 * WATER / 1000:.2f} kg water;"
        f" 10 mol/s with 2e-5, 1/2 of the time: {mass_bed * one_site / 2 / (10 * yd * .5) / 86400:.0f} days"])
    save("x_exercises", [
        f"window of 10: {ring_window(10):.3f} nm",
        f"Na86 X: {cell_mass('Na', 86):.0f} g/mol, {86 / cell_mass('Na', 86) * 1000:.2f} mmol/g",
        f"Ar at Na+ (r {ION['Na'] + constant('kinetic_diameter_ar') / 2:.3f}): {arq:.1f} kJ/mol; N2 {c[0]:.1f} {c[1]:.1f}",
        f"r x 1.1: 1/r3 {1.1**-3:.3f}, 1/r4 {1.1**-4:.3f}, 1/r2 {1.1**-2:.3f}",
        f"x for 24 Li at III in Si/Al 1: {(64 + 24) / 96:.3f}; N2 per gram 0.54 each: {24 * .54 / m_ls * 1000:.2f}",
        f"difference 5 kJ/mol instead of 9.57: {pre * math.exp(5 / rt):.2f}",
        f"pellet void 0.45: pellet {(1 - .45) * rs:.0f}, bed {(1 - eb) * .55 * rs:.0f} kg/m3",
        f"16 water: {17.4 * .5:.1f} N2; {1600 * WATER / m_ls:.1f} % by mass",
        f"sites III: X with 85 % Li {outer_lithium(86, .85):.1f}, LSX with 80 % {outer_lithium(96, .8):.1f}, 95 % {outer_lithium(96, .95):.1f}"])

    # plots
    table("ch08-turn.csv", ["deg", "n2", "o2"], [
        (a, cation_energy("N2", "Li")[0] * (3 * math.cos(math.radians(a))**2 - 1) / 2,
         cation_energy("O2", "Li")[0] * (3 * math.cos(math.radians(a))**2 - 1) / 2) for a in range(0, 91, 2)])
    table("ch08-energy.csv", ["x", "quad", "ind"], [
        (x, -cation_energy(g, ion, .2)[0], -cation_energy(g, ion, .2)[1]) for x, g, ion in
        ((1, "N2", "Li"), (2, "O2", "Li"), (4, "N2", "Na"), (5, "O2", "Na"), (7, "N2", "K"), (8, "O2", "K"))])
    table("ch08-lithium.csv", ["li", "q"], pts)
    table("ch08-water-n2.csv", ["w", "q"], [w for w in WET_N2 if w[0] < 50])
    table("ch08-water-o2.csv", ["w", "q"], [w for w in WET_O2 if w[0] < 50])
    table("ch08-curve.csv", ["r", "u", "rep", "att"], [
        (x / 100, (100 / x)**12 - 2 * (100 / x)**6, (100 / x)**12, -2 * (100 / x)**6) for x in range(88, 251, 1)])
    publish("ch08", {
        "outer_lithium_per_mass": dict(value=round(one_site, 4), unit="mmol/g", note="lithium ions at sites III of dry Li-LSX (32 per cell), per gram of crystal",
                                       tag="computed", source="companion/ch08/zeolite_forces.py", retrieved="2026-12-24"),
        "crystal_density_lilsx": dict(value=round(rho_c * 1000, 1), unit="kg/m3", note="density of a dry Li-LSX crystal, cell edge of Li-X",
                                      tag="computed", source="companion/ch08/zeolite_forces.py", retrieved="2026-12-24"),
        "water_mass_fraction_at_outer_sites": dict(value=round(32 * WATER / m_ls, 5), unit="kg/kg", note="one water molecule at each site III, mass of water per mass of dry crystal",
                                                   tag="computed", source="companion/ch08/zeolite_forces.py", retrieved="2026-12-24")})


def affinity(gas, T):
    """Langmuir constant (1/atm) of the Li-LSX granules, as in chapter 9."""
    k = gas.lower()
    return constant(f"lilsx_{k}_b0") * 101.325 * math.exp(constant(f"lilsx_{k}_heat") / (R * T))


if __name__ == "__main__":
    main()
