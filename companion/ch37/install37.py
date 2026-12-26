"""Chapter 37: every number of the site and installation lessons.

    python companion/ch37/install37.py

Drain water, anchor forces in an earthquake, pressure under a pad, sling and crane,
room air, waste-gas jet, pipe supports, open ends, tie-in reserve, two fault lists.
SI units inside; the outputs name their units. The plant is a teaching example.
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import bookdata  # noqa: E402
from bookdata import constant, publish, read  # noqa: E402
from ch34.assembly import n2_loading, sealed_pressure  # noqa: E402  (nitrogen on zeolite in a closed vessel)

R, G0 = constant("gas_constant"), 9.80665
Y0, YP, PSI = constant("air_oxygen"), 0.93, 0.35
P_HERAT = read("ch05", "pressure_herat") * 1e5
CP = read("ch05", "cp_air")
MOL_NM3 = 101325 / (R * 273.15)                       # mol in one normal cubic metre
T_HOT, T_COLD = read("design", "site_herat_temperature_hot"), read("design", "site_herat_temperature_cold")
P_WET = read("design", "site_herat_water_pressure_wet") * 1000    # Pa, wettest case of Herat
T_KABUL = 273.15 + read("design", "site_kabul_temperature_hot")
SS_HERAT, FA_HERAT = constant("vessel31_ss_herat"), constant("vessel31_soil_herat")
SS_KABUL, FA_KABUL = constant("vessel31_ss_kabul"), constant("vessel31_soil_kabul")
SEAL_MASS = constant("asm_bags_ordered") * constant("asm_bag_mass")          # vessel of Ch 34
SEAL_GAS = (constant("fat_vessel_volume")                                    # m3 open to gas
            - SEAL_MASS / constant("asm_pellet_density") * (1 - constant("psa_pellet_porosity")))
# The bed of lesson h has the size of a bed of the project; its openings are an example.
BED_D, BED_L = read("design", "vessel_inner_diameter"), read("design", "bed_height")
BED_RHO, PELLET = read("design", "bed_bulk_density"), read("design", "bed_pellet_diameter")
VOID = constant("psa_bed_porosity")
MASS, BASE, LONG, HG, REACH = 1200.0, 0.80, 1.80, 1.40, 0.75    # skid with adsorbent


def write_output(program, name, lines):
    bookdata.write_output(program, name, [w for s in lines for w in textwrap.wrap(s, 78, subsequent_indent='    ')])


# ---- boundary -------------------------------------------------------------------
def humidity_ratio(p_water, p):
    return p_water / (p - p_water)


def drain_rate(n_dry, w_in, w_out):
    """Liquid water in kg/h from the dry-air flow in mol/s."""
    return n_dry * (w_in - w_out) * constant("molar_mass_water") * 3.6


def feed_and_waste(product, y_f=Y0):
    feed = product * YP / (PSI * y_f)
    return feed, feed - product, (1 - PSI) * feed * y_f / (feed - product)


# ---- earthquake, anchors --------------------------------------------------------
def s_ds(ss, fa):
    return 2 / 3 * fa * ss


# [start: anchor]
def seismic_coefficient(sds, ap, rp, ip, z_over_h=0.0):
    """Horizontal force / weight, with the lower and upper limits of the rule."""
    k = 0.4 * ap * sds * ip / rp * (1 + 2 * z_over_h)
    return min(max(k, 0.3 * sds * ip), 1.6 * sds * ip)


def bolt_tension(weight, k, lam, h, b, d, n):
    """Tension of each of n bolts at distance d from the edge that stays down.
    weight and result in the same unit; zero when the weight alone holds."""
    return max(0.0, weight * (k * h - lam * b / 2) / (n * d))
# [end: anchor]


def bolt_bending(shear, arm, core):
    """Bending stress (Pa) of a round bolt with a free length: both ends held, one end free."""
    z = math.pi * core ** 3 / 32
    return shear * arm / 2 / z, shear * arm / z


def ring_tension(weight, k, lam, h, circle, n):
    """Largest tension of n bolts on a circle: the pull of the moment, 4 M/(n d_b), less the
    share of the reduced weight (relation of chapter 31, with k and lam of this chapter)."""
    return max(0.0, 4 * k * weight * h / (n * circle) - lam * weight / n)


def filling_pressure(least, t_fill, t_cold, gas, mass):
    """Absolute pressure (bar) at t_fill that leaves `least` bar at t_cold, zeolite inside."""
    lo, hi = least, 20.0
    for _ in range(60):
        mid = (lo + hi) / 2
        cold = sealed_pressure(mid * 1e5, t_fill, t_cold, gas, mass) / 1e5
        lo, hi = (mid, hi) if cold < least else (lo, mid)
    return hi


def cone(h_ef, fc, k=15.5):
    """Mean breakout force (kN) of one expansion anchor, uncracked, far from edges."""
    return k * math.sqrt(fc) * h_ef ** 1.5 / 1000


def edge_factor(h_ef, c1):
    r = min(1.0, c1 / (1.5 * h_ef))
    return (1 + r) / 2 * (0.7 + 0.3 * r)


def contact_pressure(n, m, b, length):
    """Eccentricity, largest pressure and the contact width of a rigid pad."""
    e = m / n
    if e <= b / 6:
        return e, n / (b * length) * (1 + 6 * e / b), b
    a = 3 * (b / 2 - e)
    return e, 2 * n / (length * a), a


# ---- lifting --------------------------------------------------------------------
def sling(weight, legs, beta):
    return weight / (legs * math.cos(beta))


def two_hooks(weight, x1, x2, height):
    """Forces of two legs from a hook over the centre of gravity."""
    b1, b2 = math.atan(x1 / height), math.atan(x2 / height)
    s = math.sin(b1 + b2)
    return weight * math.sin(b2) / s, weight * math.sin(b1) / s


def crane_load(r, crane_mass, c, a, nu):
    return crane_mass * c / (nu * (r - a))


# ---- air ------------------------------------------------------------------------
def heat_air(q, dt, t_out, p):
    """Outdoor air in m3/s that carries q (W) away with a rise dt (K)."""
    return q / (CP * dt) * R * t_out / p


def opening_area(v, k, dp, t, p):
    rho = p * 0.028965 / (R * t)
    return v * math.sqrt(k * rho / (2 * dp))


def stack_flow(q, area, height, t_out, p, cd=0.6):
    """Flow by the difference of density only: heat balance and draught together.
    Two equal openings in series share the pressure of the draught, so the factor 2 cancels."""
    v = area
    for _ in range(200):
        dt = q * R * t_out / (p * CP * v)
        v = 0.5 * (v + cd * area * math.sqrt(G0 * height * dt / t_out))
    return v, dt


# ---- waste gas ------------------------------------------------------------------
def axis_fraction(x, d, y_gas):
    """Oxygen on the axis of a round jet; x from the virtual origin."""
    return Y0 + (y_gas - Y0) * min(1.0, 5 * d / x)


def safe_distance(d, y_gas, y_limit):
    return 5 * d * (y_gas - Y0) / (y_limit - Y0)


def recirculation(r):
    """Oxygen of the intake air when a share r of it is waste gas."""
    y = Y0
    for _ in range(200):
        y_w = (1 - PSI) * y / (1 - PSI * y / YP)
        y = (1 - r) * Y0 + r * y_w
    return y, y_w


# ---- pipe -----------------------------------------------------------------------
E_CU, S_CU, A_CU, RHO_CU = 17e6 * 6894.757, 6000 * 6894.757, 9.4e-6 * 1.8, 8940.0


def tube(do, wall):
    di = do - 2 * wall
    area = math.pi / 4 * (do ** 2 - di ** 2)
    return area, math.pi / 64 * (do ** 4 - di ** 4), RHO_CU * area * G0


def span(do, wall, length):
    """Sag (m) and bending stress (Pa) between two simple supports."""
    _, i, w = tube(do, wall)
    return 5 * w * length ** 4 / (384 * E_CU * i), w * length ** 2 / 8 * do / 2 / i


def offset_leg(do, move):
    return math.sqrt(3 * E_CU * do * move / S_CU)


# ---- open ends, tie-in, lists ---------------------------------------------------
def diffusion_in(area, length, c, d=2.5e-5):
    return d * c / length * area


def draught_in(area, height, dt, t, c, cd=0.6):
    """Empty vessel: two equal openings in series, each takes half of the draught."""
    return cd * area * math.sqrt(G0 * height * dt / t) * c


def draught_pressure(height, dt, t, rho=1.2):
    return rho * G0 * height * dt / t


def bed_velocity(dp, length, eps=VOID, d=PELLET, mu=1.8e-5):
    """Superficial velocity through the bed, first (viscous) term of the Ergun equation."""
    return dp * eps ** 3 * d ** 2 / (150 * mu * (1 - eps) ** 2 * length)


def purge_ratio(n_ratio, m_blow, m_serv, p_serv, p_blow):
    return n_ratio ** 2 * (m_blow / m_serv) * (p_serv / p_blow)


def cylinders(flow, hours, reserve, volume, p1, p2, t):
    per = volume * (p1 - p2) / 101325 * 273.15 / t
    return per, math.ceil(reserve * flow * hours / per)


def two_lists(n1, n2, m):
    n = n1 * n2 / m
    found = n1 + n2 - m
    p1 = m / n2
    sd = n / m * math.sqrt(n2 * p1 * (1 - p1) * (n - n2) / (n - 1))   # spread of m, carried to N
    return n, found, n - found, sd


def corner(a, b, w):
    """Longest rectangle of width w that turns from a corridor a to a corridor b."""
    return min((b * math.sin(t) + a * math.cos(t) - w) / (math.sin(t) * math.cos(t))
               for t in (math.pi / 2 * k / 20000 for k in range(1, 20000)))


def data(name, head, rows):
    path = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data", name)
    text = "\n".join([",".join(head)] + [",".join(f"{v:.5g}" for v in r) for r in rows]) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return                                                    # unchanged: the figure stays up to date
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def project():
    """The relations of the chapter with the published values of the project, one train."""
    d = lambda key: read("design", key)                                             # noqa: E731
    pull = {}
    w = d("vessel_mass_operating") * G0 / 1000
    sds = s_ds(SS_HERAT, FA_HERAT)
    lam = 0.9 - 0.2 * sds
    bolts, circle = d("vessel_anchor_bolts"), 0.700                                 # note of vessel_anchor_bolts
    for kind, rp in (("deep", 2.5), ("shallow", 1.25)):
        k = seismic_coefficient(sds, 2.5, rp, 1.5)
        pull[kind] = (k, ring_tension(w, k, lam, d("vessel_centre_height") / 1000, circle, bolts),
                      k * w / bolts,
                      ring_tension(w, k, 1, d("vessel_centre_height") / 1000, circle, bolts))
    n_dry = d("feed_flow") * MOL_NM3 / 3600
    drain = drain_rate(n_dry, humidity_ratio(P_WET, P_HERAT), humidity_ratio(758, d("compressor_discharge_pressure") * 1e5))
    condensate = d("compressor_condensate_wet") + d("dryer_condensate_wet")
    tout, q = 273.15 + T_HOT, d("room_heat") * 1000
    room, duct = heat_air(.1 * q, 6, tout, P_HERAT), heat_air(.9 * q, 20, tout, P_HERAT)
    leak = max(d("room_air_for_waste_leak"), d("room_air_for_product_leak")) * tout / 273.15 * 101325 / P_HERAT
    bore, y_w = d("line_vent_bore"), d("balance_waste_o2_fraction")
    grain = d("bed_zeolite_mass") / constant("psa_pellet_density") * (1 - constant("psa_pellet_porosity"))
    balls = d("vessel_ball_mass") / constant("internals_ball_density")               # bulk volumes
    guard = d("bed_guard_mass") / constant("alumina_bulk_density")
    most = d("vessel_volume") - grain                                 # balls and alumina left out
    least = most - (balls + guard) * .64                              # both as solid as close packing
    seal = [filling_pressure(.95, 30, T_COLD, v, d("bed_zeolite_mass")) for v in (most, least)]
    write_output(__file__, "p_project", [
        f"feed {d('train_capacity') * d('product_purity') / (d('recovery_design') * Y0):.1f}"
        f" Nm3/h (published {d('feed_flow')}); dry air {n_dry:.3f} mol/s",
        f"condensate by the relation of the chapter {drain:.2f} kg/h; published {condensate:.2f} kg/h"
        f" = {24 * condensate:.0f} kg/day",
        f"vessel {d('vessel_mass_steel')} kg of steel, {d('vessel_mass_operating')} kg filled: W {w:.2f} kN,"
        f" centre {d('vessel_centre_height')} mm, lam {lam:.3f}",
        *[f"{kind} anchors: k {v[0]:.3f}, pull {v[1]:.2f} kN, shear {v[2]:.2f} kN;"
          f" full weight kept (lam 1): {v[3]:.2f} kN" for kind, v in pull.items()],
        f"M16: 8 diameters = {8 * 16} mm; bolts {1000 * circle * math.sin(math.pi / bolts):.0f} mm apart,"
        f" three depths {3 * 8 * 16} mm; published pull {d('vessel_anchor_pull')} (0.4 g) and"
        f" {d('vessel_anchor_pull_herat')} kN (0.62 g)",
        f"heat {q / 1000:.1f} kW: duct {duct:.2f} m3/s (published {d('room_duct_flow')}), room {room:.2f} m3/s"
        f" (published {d('room_air_flow')}) = {room * 3600:.0f} m3/h; larger leak needs {leak:.0f} m3/h",
        f"waste {d('balance_waste_flow')} Nm3/h, mean O2 {y_w}; outlet {bore * 1000:.0f} mm: to 19.5 %"
        f" {safe_distance(bore, .10, .195):.1f} m at the start of the blowdown (10 % assumed),"
        f" {safe_distance(bore, y_w, .195):.1f} m with the mean; each point of oxygen less at the start"
        f" {safe_distance(bore, .09, .195) - safe_distance(bore, .10, .195):.2f} m more, no oxygen at all"
        f" {safe_distance(bore, 0, .195):.1f} m",
        f"closed vessel: gas volume between {least:.3f} and {most:.3f} m3, zeolite {d('bed_zeolite_mass')} kg;"
        f" 0.95 bar at {T_COLD:.0f} C needs {seal[0]:.2f} to {seal[1]:.2f} bar abs at 30 C;"
        f" at {T_HOT:.0f} C up to {sealed_pressure(seal[1] * 1e5, 30, T_HOT, least, d('bed_zeolite_mass')) / 1e5:.1f} bar;"
        f" filled to 1.12 bar at 30 C it falls to"
        f" {sealed_pressure(1.12e5, 30, T_COLD, least, d('bed_zeolite_mass')) / 1e5:.2f} to"
        f" {sealed_pressure(1.12e5, 30, T_COLD, most, d('bed_zeolite_mass')) / 1e5:.2f} bar"])


def main():
    kN = 1000.0
    feed, waste, y_w = feed_and_waste(20.0)
    w1, w2 = humidity_ratio(P_WET, P_HERAT), humidity_ratio(758, 8.5e5)
    n_dry = feed * MOL_NM3 / 3600
    dr = drain_rate(n_dry, w1, w2)
    write_output(__file__, "a_boundary", [
        f"feed {feed:.1f}  waste {waste:.1f} Nm3/h  O2 in waste {y_w:.4f}",
        f"dry air {n_dry:.3f} mol/s  humidity ratio in {w1:.5f}  out {w2:.5f}",
        f"drain {dr:.2f} kg/h = {24 * dr:.0f} kg/day;  40 L full in {40 / dr:.1f} h"])

    W = MASS * G0 / kN
    out = [f"weight {W:.2f} kN  tipping without bolts at k = b/2h = {BASE / 2 / HG:.3f}"]
    keep = {}
    for city, ss, fa in (("Herat", SS_HERAT, FA_HERAT), ("Kabul", SS_KABUL, FA_KABUL)):
        sds = s_ds(ss, fa)
        lam = 0.9 - 0.2 * sds
        for kind, rp in (("deep", 2.5), ("shallow", 1.25)):
            k = seismic_coefficient(sds, 2.5, rp, 1.5)
            t = bolt_tension(W, k, lam, HG, BASE, REACH, 2)
            keep[city, kind] = (k, lam, t)
            out.append(f"{city:6s}{kind:8s} SDS {sds:.3f} lam {lam:.3f} k {k:.3f} F {k * W:.2f}"
                       f" kN  M {k * W * HG:.2f} hold {lam * W * BASE / 2:.2f} kNm"
                       f" T {t:.2f} V {k * W / 4:.2f} kN")
    k, lam, t = keep["Herat", "shallow"]
    out.append(f"T with twice the mass {bolt_tension(2 * W, k, lam, HG, BASE, REACH, 2):.2f} kN;"
               f" as a hanging mass {t * 1000 / G0:.0f} kg")
    write_output(__file__, "b_anchor", out)

    pad_b, pad_l, pad_t = 1.4, 2.4, 0.3
    pad = pad_b * pad_l * pad_t * 24
    n = W + pad
    m = k * W * (HG + pad_t)
    e, q, a = contact_pressure(n, m, pad_b, pad_l)
    ew = k * W * HG / W                               # no pad: the skid turns about its own base
    held, free = bolt_bending(keep["Herat", "deep"][0] * W * 1000 / 4, .050, .0104)
    lines = [f"cone, fc 20 MPa: h 10 {cone(10, 20):.2f}  40 {cone(40, 20):.1f}  60 {cone(60, 20):.1f}"
             f"  100 {cone(100, 20):.1f} kN",
             f"edge factor h 60 at c1 40 mm {edge_factor(60, 40):.3f} -> {cone(60, 20) * edge_factor(60, 40):.1f} kN",
             f"skid alone on its base {W / (BASE * LONG):.1f} kPa; feet 4 x 100x100 mm {W / .04 / 1000:.2f} MPa",
             f"pad {pad:.1f} kN  N {n:.1f} kN  still {n / (pad_b * pad_l):.1f} kPa",
             f"M {m:.2f} kNm  e {e:.3f} m  b/6 {pad_b / 6:.3f}  contact {a:.2f} m  largest {q:.1f} kPa",
             f"no pad at all: e {ew:.2f} m against half base {BASE / 2:.2f} m",
             f"screed 50 mm counted in the arm: M {k * W * (HG + pad_t + .05):.2f} kNm",
             f"M12, core 10.4 mm, 50 mm of screed gives no side support: bending {held / 1e6:.0f}"
             f" MPa (head held) to {free / 1e6:.0f} MPa (head free)",
             f"Rp 1.5 (FEMA 451): T {bolt_tension(W, k * 1.25 / 1.5, lam, HG, BASE, REACH, 2):.2f} kN;"
             f" with 1.3 times the force: k {k * 1.25 / 1.5 * 1.3:.2f}"
             f" T {bolt_tension(W, k * 1.25 / 1.5 * 1.3, lam, HG, BASE, REACH, 2):.2f} kN",
             f"3 ksf = {3 * 47.88:.0f} kPa, 1 ksf = {47.88:.0f} kPa, with 1/3 more {47.88 * 4 / 3:.0f}"]
    write_output(__file__, "c_floor", lines)

    half = math.hypot(1.6, .7) / 2
    lines = [f"half diagonal {half:.3f} m"]
    for h in (1.0, .5):
        be = math.atan(half / h)
        lines.append(f"hook {h} m: beta {math.degrees(be):.1f}  four legs {sling(W, 4, be):.2f}"
                     f"  two legs {sling(W, 2, be):.2f} kN  inward {sling(W, 2, be) * math.sin(be):.2f}")
    for b in (0, 30, 45, 60, 75):
        lines.append(f"beta {b}: factor {1 / math.cos(math.radians(b)):.2f}")
    lines.append(f"start of hoist 1 m/s in 0.5 s: factor {1 + 2 / G0:.2f}; slack fall 0.1 m, stretch 0.02 m:"
                 f" {1 + math.sqrt(1 + 2 * .1 / .02):.1f}")
    for r in (2.7, 6, 9, 12):
        lines.append(f"crane at {r} m: {crane_load(r, 12000, 1.5, 1.0, 4 / 3):.0f} kg")
    lines.append(f"largest radius for 1350 kg {1 + 13500 / 1350:.1f} m")
    write_output(__file__, "d_lift", lines)

    Q, tout = 30e3, 273.15 + T_HOT
    v5, v20 = heat_air(Q, 5, tout, P_HERAT), heat_air(.9 * Q, 20, tout, P_HERAT)
    v3 = heat_air(.1 * Q, 5, tout, P_HERAT)
    n_room = P_HERAT * 120 / (R * tout)
    vs, dts = stack_flow(.1 * Q, .5, 2.5, tout, P_HERAT)
    write_output(__file__, "e_air", [
        f"molar volume {R * tout / P_HERAT:.5f} m3/mol; rise 5 K: {v5:.2f} m3/s = {v5 * 3600:.0f} m3/h"
        f" = {v5 * 30:.0f} 1/h",
        f"duct 27 kW, 20 K: {v20:.2f} m3/s = {v20 * 3600:.0f} m3/h; room 3 kW, 5 K: {v3:.3f} m3/s ="
        f" {v3 * 3600:.0f} m3/h",
        f"Kabul/Herat at 35 and 42 C: {read('ch05', 'pressure_herat') / read('ch05', 'pressure_kabul') * T_KABUL / tout:.3f}",
        f"no air: {Q / (n_room * (CP - R)) * 60:.1f} K/min in 120 m3 ({n_room:.0f} mol), closed;"
        f" {Q / (n_room * CP) * 60:.1f} K/min in a room with leaks (constant pressure)",
        f"grille for {v20 + v3:.2f} m3/s, K 2.5, 25 Pa: {opening_area(v20 + v3, 2.5, 25, tout, P_HERAT):.2f} m2;"
        f" for the room stream {v3:.2f} m3/s alone {opening_area(v3, 2.5, 25, tout, P_HERAT):.2f} m2",
        f"stack, two louvers of 0.5 m2, 2.5 m, 3 kW: {vs:.3f} m3/s, rise {dts:.1f} K;"
        f" 30 kW: rise {stack_flow(Q, .5, 2.5, tout, P_HERAT)[1]:.0f} K",
        f"cooling air taken from the room: 3 kW warms 1.35 m3/s by {.1 * Q * R * tout / (P_HERAT * CP * v20):.1f} K;"
        f" to cool that stream from 42 to 35 C {v20 * P_HERAT / (R * tout) * CP * 7 / 1000:.1f} kW",
        f"720 m3/h with 30 kW: rise {Q * R * tout / (P_HERAT * CP * .2):.0f} K"])
    rows = []
    for i in range(1, 121):
        v = i * 200 / 3600
        rows.append([i * .2] + [T_HOT + q_ * R * tout / (P_HERAT * CP * v) for q_ in (Q, .1 * Q)])
    data("ch37-air.csv", ["v", "all", "duct"], rows)

    d = .10
    vw = waste / 3600 * MOL_NM3 * R * 293.15 / P_HERAT          # real volume, 20 C, Herat
    u = vw / (math.pi / 4 * d ** 2)
    lines = [f"waste gas {waste:.1f} Nm3/h = {vw * 3600:.0f} m3/h = {vw:.4f} m3/s at 20 C in Herat;"
             f" exit speed {u:.2f} m/s;  axis O2 at 3 m {axis_fraction(3, d, y_w):.4f}"]
    for name, dd, yg, yl in (("mean waste", d, y_w, .195), ("start of blowdown", d, .10, .195),
                             ("same, d 200 mm", .2, .10, .195), ("same, d 50 mm", .05, .10, .195),
                             ("product, d 25", .025, .93, .235)):
        lines.append(f"{name:18s} d {dd * 1000:.0f} mm y {yg:.3f} -> {safe_distance(dd, yg, yl):.2f} m")
    lines.append(f"jet is as slow as 2 m/s wind at {5 * d * u / 2:.1f} m")
    for r in (.1, .2, .5):
        yf, yw = recirculation(r)
        lines.append(f"share of waste in intake {r}: feed {yf:.4f} waste {yw:.4f} output {yf / Y0:.3f}")
    lines.append(f"court 3 m x 3 m, 0.5 m/s: share {vw / (4.5 + vw):.4f}"
                 f" O2 lower by {100 * (Y0 - y_w) * vw / (4.5 + vw):.2f} points")
    write_output(__file__, "f_exhaust", lines)
    data("ch37-exhaust.csv", ["x", "d50", "d100", "d200"],
         [[x / 20] + [100 * axis_fraction(x / 20, q_, .10) for q_ in (.05, .1, .2)] for x in range(5, 201)])

    area, inertia, w = tube(.028, .0009)
    lines = [f"28 x 0.9: area {area * 1e6:.1f} mm2, I {inertia * 1e12:.0f} mm4, weight {w:.2f} N/m"]
    for L in (2, 4):
        s, st = span(.028, .0009, L)
        lines.append(f"span {L} m: sag {s * 1000:.2f} mm, stress {st / 1e6:.1f} MPa")
    move = A_CU * 57 * 40
    lines += [f"alpha {A_CU:.3e}  40 m, 57 K: {move * 1000:.1f} mm; offset {offset_leg(.028, move):.2f} m",
              f"held at both ends {E_CU * A_CU * 57 / 1e6:.0f} MPa; buckles at"
              f" {math.pi ** 2 * E_CU * inertia / area / 4 / 1e6:.1f} MPa (2 m), reached after"
              f" {math.pi ** 2 * inertia / area / 4 / A_CU:.0f} K; clamps closer than"
              f" {math.sqrt(math.pi ** 2 * inertia / area / (A_CU * 57)):.2f} m stop the wave, force on the"
              f" ends {E_CU * A_CU * 57 * area / 1000:.1f} kN",
              f"E {E_CU / 1e9:.1f} GPa, allowable {S_CU / 1e6:.1f} MPa"]
    write_output(__file__, "g_support", lines)

    A = math.pi / 4 * .05 ** 2
    di, dr2 = diffusion_in(A, .1, 10), draught_in(A, 2, 5, 293, 10)
    dpd = draught_pressure(2, 5, 293)
    ub = bed_velocity(dpd, BED_L)
    bed = ub * math.pi / 4 * BED_D ** 2 * 10
    zeo = BED_RHO * math.pi / 4 * BED_D ** 2 * BED_L
    seal = lambda p1, t1, t2: sealed_pressure(p1 * 1e5, t1, t2, SEAL_GAS, SEAL_MASS) / 1e5  # noqa: E731
    cold_k = 273.15 + T_COLD
    lo = filling_pressure(.95, 30, T_COLD, SEAL_GAS, SEAL_MASS)
    b_ratio = math.exp(constant("lilsx_n2_heat") / R * (1 / cold_k - 1 / 303.15))    # b cold / b warm
    in_gas = 1.12e5 * SEAL_GAS / (R * 303.15)
    on_zeo = SEAL_MASS * n2_loading(1.12e5, 30)
    write_output(__file__, "h_open", [
        f"area {A * 1e4:.2f} cm2; one end, by diffusion {di * 3600:.3f} g/h;"
        f" two ends of an empty vessel {dr2 / 10 / A / .6:.2f} m/s, {dr2 * 3600:.1f} g/h; ratio {dr2 / di:.0f}",
        f"draught {dpd:.2f} Pa; through {BED_L} m of bed {ub:.2e} m/s, {bed * 3600:.2f} g/h; ratio {bed / di:.0f};"
        f" wind of 2 m/s: {.5 * 1.2 * 4:.1f} Pa = {.5 * 1.2 * 4 / dpd:.0f} times the draught",
        f"60 h: {di * 3600 * 60:.1f} g and {bed * 3600 * 60:.0f} g; bed {zeo:.0f} kg, 0.1 % = {zeo:.0f} g after"
        f" {zeo / di / 86400:.0f} and {zeo / bed / 86400:.0f} days",
        f"no zeolite: 1.0 bar abs at 30 C -> {cold_k / 303.15:.3f} bar at {T_COLD:.0f} C;"
        f" least filling pressure for 0.95 bar at {T_COLD:.0f} C {.95 * 303.15 / cold_k:.3f} bar abs at 30 C",
        f"with zeolite (vessel of Ch 34): 1.12 bar at 30 C -> {seal(1.12, 30, T_COLD):.2f} bar at {T_COLD:.0f} C;"
        f" least filling pressure {lo:.1f} bar abs, at {T_HOT:.0f} C {seal(lo, 30, T_HOT):.1f} bar;"
        f" 1.1 bar at 20 C -> {seal(1.1, 20, -10):.2f} bar at -10 C",
        f"by hand: at 1.12 bar and 30 C {in_gas:.0f} mol in the gas, {on_zeo:.0f} mol on the zeolite"
        f" ({100 * on_zeo / (in_gas + on_zeo):.0f} %); b grows {b_ratio:.2f} times down to {T_COLD:.0f} C;"
        f" with an unchanged loading {1.12 / b_ratio:.2f} bar",
        f"the same vessel, closed at 25 C to keep 1.10 bar at {T_COLD:.0f} C (rule of Ch 34):"
        f" {filling_pressure(1.10, 25, T_COLD, SEAL_GAS, SEAL_MASS):.2f} bar; published by Ch 34"
        f" {read('ch34', 'example_seal_pressure'):.2f}",
        f"blow with N2 at 1 bar, service O2 at 5 bar, same molar flow: C {purge_ratio(1, 28.013, 31.998, 5, 1):.2f};"
        f" least flow ratio {1 / math.sqrt(purge_ratio(1, 28.013, 31.998, 5, 1)):.2f}"])

    per, nc = cylinders(12, 3, 2, .040, 150e5, 10e5, 293.15)
    write_output(__file__, "i_connect", [
        f"one cylinder {per:.2f} Nm3; 12 Nm3/h, 3 h, factor 2: {nc} cylinders;"
        f" lasts {nc * per / 12:.1f} h",
        f"orders of 4 lines {math.factorial(4)}; wrong ones {math.factorial(4) - 1}"])

    n_, found, left, sd = two_lists(24, 20, 15)
    write_output(__file__, "j_list", [
        f"N {n_:.1f}  found {found}  left {left:.1f}  sd {sd:.1f}  p1 {15 / 20:.2f} p2 {15 / 24:.3f}",
        f"faults of two kinds (0.9 and 0.3): estimate / true {.6 ** 2 / .45:.2f}; really missed"
        f" {(.01 + .49) / 2:.2f}, estimate says {.8 - (1.2 - .45):.2f}"])

    f1, f2 = two_hooks(900 * G0 / kN, .7, 1.3, 1.2)
    kb, lb, _ = keep["Kabul", "shallow"]
    w5 = 500 * G0 / kN
    write_output(__file__, "m_examples", [
        f"receiver in Kabul: W {w5:.3f} k {kb:.3f} lam {lb:.3f} F {kb * w5:.2f}"
        f" T {bolt_tension(w5, kb, lb, 1.1, .7, .65, 2):.2f} kN V {kb * w5 / 4:.2f};"
        f" the same in Herat T {bolt_tension(w5, k, lam, 1.1, .7, .65, 2):.2f} kN",
        f"two hooks 900 kg: W {900 * G0 / kN:.3f} angles {math.degrees(math.atan(.7 / 1.2)):.1f}"
        f" {math.degrees(math.atan(1.3 / 1.2)):.1f}  F1 {f1:.2f} F2 {f2:.2f} kN",
        f"corner 1.2/1.2, w 0.8: {corner(1.2, 1.2, .8):.3f} m;  1.2/1.5: {corner(1.2, 1.5, .8):.3f} m"])

    thin = 40 * RHO_CU * G0 * 8 / (384 * E_CU * .0271 ** 2)
    write_output(__file__, "z_checks", [
        f"half cantilever moment check: offset 28 mm {offset_leg(.028, move):.3f} m",
        f"thin tube sag/span at 2 m: {thin:.2e} -> {thin * 2000:.2f} mm"])
    k3 = seismic_coefficient(s_ds(SS_HERAT, FA_HERAT), 1.0, 2.5, 1.5)
    be = math.atan(.6 / 1.5)
    s15 = span(.015, .0007, 1.5)[0]
    e2, q2, a2 = contact_pressure(30, 9, 1.2, 2.0)
    write_output(__file__, "x_exercises", [
        f"1 drain at 40 Nm3/h {2 * dr:.1f} kg/h",
        f"2 rigid compressor: k by formula {.4 * s_ds(SS_HERAT, FA_HERAT) * 1.5 / 2.5:.3f}, limit {k3:.3f}",
        f"3 pad e {e2:.2f} contact {a2:.2f} q {q2:.1f}",
        f"4 sling 800 kg beta {math.degrees(be):.1f}: {sling(800 * G0 / kN, 2, be):.2f} kN",
        f"5 Kabul 20 kW 35 C 6 K: {heat_air(20e3, 6, T_KABUL, read('ch05', 'pressure_kabul') * 1e5):.2f} m3/s",
        f"6 product vent d 15 mm: {safe_distance(.015, .93, .235):.2f} m",
        f"7 sag 15 x 0.7 at 1.5 m {s15 * 1000:.2f} mm; 25 m, 45 K: {A_CU * 45 * 25 * 1000:.1f} mm,"
        f" leg {offset_leg(.015, A_CU * 45 * 25):.2f} m",
        "8 lists 18, 15, 9: N %.0f found %d left %.0f" % two_lists(18, 15, 9)[:3]])

    project()

    def rec(value, unit, note):
        return dict(value=value, unit=unit, note=note, tag="computed", source="companion/ch37/install37.py",
                    retrieved="2026-12-25")
    publish("ch37", {
        "example_anchor_tension": rec(round(t, 2), "kN", "example skid, Herat, shallow anchors, each of two bolts"),
        "example_room_heat_air": rec(round(v5 * 3600), "m3/h", "30 kW into the room, rise 5 K, 42 C, Herat"),
        "example_drain": rec(round(dr, 2), "kg/h", "condensate, 20 Nm3/h product, wettest month of Herat")})


if __name__ == "__main__":
    main()
