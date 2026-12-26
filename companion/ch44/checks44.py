"""Chapter 44, review lessons and examples: hand checks of the simulator, the cost of
a wrong interface, and the numbers of the worked examples and exercises.

    python companion/ch44/checks44.py
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read             # noqa: E402
from ch44 import model44 as M, surrogate44 as SG                                  # noqa: E402

YN, YO, YA = (constant(f"air_{g}") for g in ("nitrogen", "oxygen", "argon"))
AIR_FACTOR = 11.0                              # air per product, sheet of a maker (inmatec2025)
T_CYCLE = 86.0                                 # s, base case of the simulator


# [start: balance]
def balance_check():
    """Balances alone, no cycle model: what must be true of the simulator's answer."""
    psi, feed, bed = (read("psa", k) for k in ("recovery", "specific_feed", "bed_size_factor"))
    n2 = feed * (YN + YA + YO) - 1 - feed * YO * (1 - psi) - feed * YA + 0.93 * YA / YO
    rate = n2 * M.CN / 3600                    # mol N2 per s for 1 Nm3/h of product
    loading = rate * T_CYCLE / bed             # mol/kg per cycle, zeolite of both beds
    return {"feed_from_recovery": 0.93 / (YO * psi), "feed_simulator": feed,
            "argon": 0.93 * YA / YO, "argon_simulator": read("psa", "argon_in_product"),
            "nitrogen_removed": n2, "net_loading": loading,
            "ceiling": read("ch15", "recovery_ceiling_no_purge"), "recovery": psi}
# [end: balance]


def stations(n):
    return n * (n - 1) // 2


def quantile_z(p):
    from scipy.special import ndtri
    return float(ndtri(p))


def project():
    """Values of the running project that lesson j and the self tests quote."""
    psi, cap = read("design", "recovery_design"), read("design", "train_capacity")
    low = read("design", "product_purity") / (YO * AIR_FACTOR)
    f_dead, f_age = (read("design", f"recovery_factor_{k}") for k in ("dead_gas", "ageing"))
    f_model, f_equal = read("design", "recovery_factor_model"), read("ch22", "recovery_factor_equal_purity")
    return [f"air factor {AIR_FACTOR:.0f}: recovery {low:.3f}, ratio {low / read('psa', 'recovery'):.3f}",
            f"one train at that recovery: {cap} x {low:.3f} / {psi} = {cap * low / psi:.1f} Nm3/h, "
            f"demand {M.DEMAND}",
            f"factors of chapter 22: {f_model} x {f_dead} x {f_age} = {f_model * f_dead * f_age:.3f}; "
            f"equal purity {f_equal}: {f_equal * f_dead * f_age:.3f}",
            f"generator {read('design', 'generator_size')} kVA, both trains "
            f"{read('design', 'generator_size_two_trains')} kVA"]


def criteria():
    """Two rules for "enough" after both measurements (lesson j), in logarithms."""
    x, rng = M.sample(), np.random.default_rng(5)
    cap = float(np.median(M.capacity(x, M.PLACE["herat"]["p_amb"])))
    s_c = float(np.log(M.tested(x, rng)).std())
    s_d = math.sqrt(math.log(1 + (math.hypot(M.U_FLOW, M.U_GROWTH) / M.DEMAND) ** 2))
    have = math.log((0.70 / 0.50) ** 2 / (M.DEMAND / cap))
    return (f"ln of the ratio of medians, s {s_c:.3f} and {s_d:.3f}: two quantiles "
            f"{1.645 * (s_c + s_d):.3f}, 95 % probability "
            f"{1.645 * math.hypot(s_c, s_d):.3f}; bed of 0.70 m {have:.3f}")


def exercises():
    """The numbers of the exercises and self tests that the lessons do not have."""
    lam, phi = 4.0, lambda z: 0.5 * math.erfc(-z / math.sqrt(2))
    tau = lam * (24 + 6) / 8760
    s8 = math.hypot(0.108, 0.05)
    z8 = math.log(40 / 33.5) / s8
    n0 = 45 / (293.15 / 273.15)
    return [
        f"ex 2: wait 24 h: tau {tau:.4f}, down {8760 * tau / (1 + tau):.0f} h/yr",
        f"ex 4: with the common error {math.sqrt(0.15**2 + 0.12**2 / 3):.3f}, without "
        f"{0.12 / math.sqrt(3):.3f}",
        f"ex 5: {-15 + math.sqrt(0.1 * 57 * 31.2):.2f} C",
        f"ex 7: {math.sqrt(0.02 * 0.98 / 500):.4f}; N {0.02 * 0.98 / 0.002**2:.0f}",
        f"ex 8: s {s8:.4f}, z {z8:.3f}, P {phi(z8):.3f}, needed "
        f"{33.5 * math.exp(1.645 * s8):.1f}",
        f"ex 9: {n0:.1f}, then {n0 / 0.93:.1f} Nm3/h",
        *project(),
        f"Kabul with the compressor of Herat: "
        f"{M.PLACE['herat']['free_air'] / M.PLACE['kabul']['free_air']:.3f}",
        f"part after 90 days: tau {4 * 2167 / 8760:.3f}",
        criteria(),
    ]


def main():
    r = balance_check()
    out = [f"{k:20s} {v:.4f}" for k, v in r.items()]
    out.append(f"interfaces between 4 and 6 groups: {stations(4)}, {stations(6)}")
    x = M.sample()
    base = M.enough(x)
    p = M.PLACE["herat"]["p_amb"]
    out.append(f"P(enough) as it stands {100 * base:.1f} %")
    # interface faults, one at a time
    k20 = 293.15 / 273.15
    out.append(f"demand read at 20 C instead of 0 C: factor {k20:.4f}")
    q = dict(x, demand=x["demand"] * k20)
    out.append(f"  if 33.5 were m3/h at 0 C but written for 20 C ...: P {100 * M.enough(q):.1f} %")
    pure = dict(x, demand=x["demand"] / 0.93)
    out.append(f"  33.5 taken as pure O2, not product: factor {1 / 0.93:.4f}, P "
               f"{100 * M.enough(pure):.1f} %")
    n = M.nominal()
    low = dict(n, p_gauge=n["p_gauge"] - p)    # 'gauge' setting read as absolute
    cap0, cap1 = float(M.bed_state(n, p)[0]), float(M.bed_state(low, p)[0])
    out.append(f"  {n['p_gauge']:.0f} kPa taken as absolute: beds {cap1 / cap0 - 1:+.3f} "
               "(outside the range of the surrogate)")
    SG.save("i_review", out)

    # worked examples and exercises
    out = []
    # example 1: suction flow of the compressor for a given product
    v, u = {"V": 25.0, "psi": 0.40, "phi": 1.20}, {"V": 2.0, "psi": 0.03, "phi": 0.03}
    f = v["V"] * 0.93 / (YO * v["psi"]) * v["phi"]
    rel = {k: u[k] / v[k] for k in v}
    uc = math.sqrt(sum(a * a for a in rel.values()))
    out.append(f"example 1: suction {f:.1f} m3/h, relative {', '.join(f'{k} {a:.4f}' for k, a in rel.items())}"
               )
    out.append(f"   u_c {uc:.4f} = {uc * f:.1f} m3/h; both V and psi from one wrong meter "
               f"(+5 %): {(1.05 / 1.05 - 1):.3f}")
    # example 2: number of samples
    for pp, tol in ((0.05, 0.01), (0.05, 0.005), (0.001, 0.0002)):
        out.append(f"example 2: p {pp}, standard error {tol}: N = {pp * (1 - pp) / tol ** 2:.0f}")
    # example 3: update
    up = M.update(0.20, 0.08)
    out.append(f"example 3: update(0.20, 0.08) = {up:.4f}; weight {0.2**2/(0.2**2+0.08**2):.4f}")
    out.append(f"   margin factor 95 %: {math.exp(1.645 * 0.20):.3f} -> {math.exp(1.645 * up):.3f}")
    a, b, c = -17.0, 12.05, 35.0
    var = (a * a + b * b + c * c - a * b - a * c - b * c) / 18
    out.append(f"exercise: Kabul triangle mean {(a + b + c) / 3:.2f}, u {math.sqrt(var):.2f} K")
    lam, w = 4.0, 48.0
    tau = lam * (w + 6) / 8760
    out.append(f"exercise: 4 faults, 48 + 6 h: down {8760 * tau / (1 + tau):.0f} h/yr, "
               f"A {1 / (1 + tau):.4f}")
    # two trains with a common error
    uo, uk = 0.10, 0.20
    one = math.hypot(uo, uk)
    two = math.sqrt(uo ** 2 / 2 + uk ** 2)
    out.append(f"two trains: one {one:.4f}, two {two:.4f}, if independent {one / math.sqrt(2):.4f}")
    # second-order shift of 1/m for m uniform 0.65..1
    m, s = 0.825, 0.35 / math.sqrt(12)
    exact = math.log(1 / 0.65) / 0.35
    out.append(f"mean of 1/m: straight {1 / m:.4f}, second order {1 / m + s * s / m ** 3:.4f}, "
               f"exact {exact:.4f}")
    # interaction by hand: y = p q, p and q = 1 +- 0.3 (two values each)
    grid = np.array([[pp * qq for qq in (0.7, 1.3)] for pp in (0.7, 1.3)])
    V = grid.var()
    vp = grid.mean(1).var()
    out.append(f"table 2x2: {grid.round(2).tolist()}, V {V:.4f}, V_p {vp:.4f}, rest "
               f"{V - 2 * vp:.4f}; S {vp / V:.4f}, T {1 - vp / V:.4f}")
    out += exercises()
    SG.save("m_examples", out)


if __name__ == "__main__":
    main()
