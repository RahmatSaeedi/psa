"""Chapter 3: thermodynamic data of the gases, adiabatic flame temperature of a CH2 chain.

NASA seven-coefficient polynomials, copied from the GRI-Mech 3.0 file thermo30.dat
(gri30 in references.bib). Range 300 to 3500 K (N2 to 5000 K).
"""
from __future__ import annotations

import math

R = 8.314462618

# [cold a1..a7] below 1000 K, [hot a1..a7] above
GAS = {
    "O2": ((3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, -1063.94356, 3.65767573),
           (3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, -1088.45772, 5.45323129)),
    "N2": ((3.298677, 1.4082404e-3, -3.963222e-6, 5.641515e-9, -2.444854e-12, -1020.8999, 3.950372),
           (2.92664, 1.4879768e-3, -5.68476e-7, 1.0097038e-10, -6.753351e-15, -922.7977, 5.980528)),
    "CO2": ((2.35677352, 8.98459677e-3, -7.12356269e-6, 2.45919022e-9, -1.43699548e-13, -48371.9697, 9.90105222),
            (3.85746029, 4.41437026e-3, -2.21481404e-6, 5.23490188e-10, -4.72084164e-14, -48759.166, 2.27163806)),
    "H2O": ((4.19864056, -2.0364341e-3, 6.52040211e-6, -5.48797062e-9, 1.77197817e-12, -30293.7267, -0.849032208),
            (3.03399249, 2.17691804e-3, -1.64072518e-7, -9.7041987e-11, 1.68200992e-14, -30004.2971, 4.9667701)),
    "CO": ((3.57953347, -6.1035368e-4, 1.01681433e-6, 9.07005884e-10, -9.04424499e-13, -14344.086, 3.50840928),
           (2.71518561, 2.06252743e-3, -9.98825771e-7, 2.30053008e-10, -2.03647716e-14, -14151.8724, 7.81868772)),
    "H2": ((2.34433112, 7.98052075e-3, -1.9478151e-5, 2.01572094e-8, -7.37611761e-12, -917.935173, 0.683010238),
           (3.3372792, -4.94024731e-5, 4.99456778e-7, -1.79566394e-10, 2.00255376e-14, -950.158922, -3.20502331)),
    "OH": ((3.99201543, -2.40131752e-3, 4.61793841e-6, -3.88113333e-9, 1.3641147e-12, 3615.08056, -0.103925458),
           (3.09288767, 5.48429716e-4, 1.26505228e-7, -8.79461556e-11, 1.17412376e-14, 3858.657, 4.4766961)),
    "O": ((3.1682671, -3.27931884e-3, 6.64306396e-6, -6.12806624e-9, 2.11265971e-12, 29122.2592, 2.05193346),
          (2.56942078, -8.59741137e-5, 4.19484589e-8, -1.00177799e-11, 1.22833691e-15, 29217.5791, 4.78433864)),
    "H": ((2.5, 0, 0, 0, 0, 25473.6599, -0.446682853), (2.5, 0, 0, 0, 0, 25473.6599, -0.446682914)),
    "NO": ((4.2184763, -4.638976e-3, 1.1041022e-5, -9.3361354e-9, 2.803577e-12, 9844.623, 2.2808464),
           (3.2606056, 1.1911043e-3, -4.2917048e-7, 6.9457669e-11, -4.0336099e-15, 9920.9746, 6.3693027)),
}


def _a(gas, T):
    return GAS[gas][0 if T < 1000 else 1]


def cp(gas, T):
    """J/(mol K)"""
    a = _a(gas, T)
    return R * (a[0] + T * (a[1] + T * (a[2] + T * (a[3] + T * a[4]))))


def h(gas, T):
    """J/mol, enthalpy of formation included."""
    a = _a(gas, T)
    return R * (T * (a[0] + T * (a[1] / 2 + T * (a[2] / 3 + T * (a[3] / 4 + T * a[4] / 5)))) + a[5])


def s(gas, T):
    """J/(mol K) at 1 atm."""
    a = _a(gas, T)
    return R * (a[0] * math.log(T) + T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * a[4] / 4))) + a[6])


def g(gas, T):
    return h(gas, T) / (R * T) - s(gas, T) / R


# ---- products of CH2 + 1.5 O2 + 1.5 (1-y)/y N2 --------------------------------
def solve(f, x, tol=1e-10):
    """Damped Newton with a numerical Jacobian, for a few unknowns."""
    n = len(x)
    for _ in range(400):
        r = f(x)
        if max(abs(v) for v in r) < tol:
            return x
        J = []
        for j in range(n):
            xx = list(x)
            xx[j] += 1e-6
            J.append([(p - q) / 1e-6 for p, q in zip(f(xx), r)])
        A = [[J[j][i] for j in range(n)] + [-r[i]] for i in range(n)]
        for i in range(n):
            k = max(range(i, n), key=lambda m: abs(A[m][i]))
            A[i], A[k] = A[k], A[i]
            for m in range(i + 1, n):
                c = A[m][i] / A[i][i]
                A[m] = [u - c * v for u, v in zip(A[m], A[i])]
        d = [0.0] * n
        for i in reversed(range(n)):
            d[i] = (A[i][n] - sum(A[i][k] * d[k] for k in range(i + 1, n))) / A[i][i]
        big = max(1.0, max(abs(v) for v in d) / 1.0)
        x = [u + v / big for u, v in zip(x, d)]
    raise RuntimeError("no convergence")


def equilibrium(T, P, y, start=None, hc=2.0):
    """Partial pressures (atm) of the ten species at T (K), P (atm), O2 fraction y of the
    oxidiser, H atoms per C atom hc. Independent: CO2, H2O, O2, N2. Returns (pressures, unknowns)."""
    nu = 1 + hc / 4                                        # mol O2 per mol C
    n2 = (1 - y) / y                                       # mol N2 per mol O2
    dg = {
        "CO": g("CO2", T) - g("CO", T) - 0.5 * g("O2", T),            # CO2 = CO + 1/2 O2
        "H2": g("H2O", T) - g("H2", T) - 0.5 * g("O2", T),
        "OH": 0.5 * g("H2O", T) + 0.25 * g("O2", T) - g("OH", T),
        "H": 0.5 * g("H2O", T) - 0.25 * g("O2", T) - g("H", T),
        "O": 0.5 * g("O2", T) - g("O", T),
        "NO": 0.5 * g("O2", T) + 0.5 * g("N2", T) - g("NO", T)}

    def species(x):
        c, w, o, n = x
        p = {"CO2": c, "H2O": w, "O2": o, "N2": n, "CO": dg["CO"] + c - o / 2, "H2": dg["H2"] + w - o / 2,
             "OH": dg["OH"] + w / 2 + o / 4, "H": dg["H"] + w / 2 - o / 4, "O": dg["O"] + o / 2,
             "NO": dg["NO"] + o / 2 + n / 2}
        if y >= 1:
            p["N2"] = p["NO"] = -99.0
        return {k: math.exp(v) for k, v in p.items()}

    def f(x):
        p = species(x)
        C = p["CO2"] + p["CO"]
        H = 2 * p["H2O"] + 2 * p["H2"] + p["OH"] + p["H"]
        O = 2 * p["CO2"] + p["CO"] + p["H2O"] + 2 * p["O2"] + p["OH"] + p["O"] + p["NO"]
        N = 2 * p["N2"] + p["NO"]
        return [math.log(H / C / hc), math.log(O / C / (2 * nu)), math.log(sum(p.values()) / P),
                math.log(N / C / (2 * nu * n2)) if y < 1 else x[3]]

    x = start or [math.log(P * .1), math.log(P * .1), math.log(P * .02), math.log(P * .7) if y < 1 else 0.0]
    x = solve(f, x)
    return species(x), x


def heat_of_ch2(per_gram_gross, water_latent):
    """J per mol of CH2, water as vapour, from the gross heat of combustion (J/g)."""
    return per_gram_gross * 14.027 - water_latent


def flame_equilibrium(y, heat, P=1.0, T0=298.15, hc=2.0):
    """Adiabatic flame temperature (K) with dissociation; stoichiometric; `heat` J per mol C
    (water as vapour) of a fuel with hc atoms of H per atom of C."""
    nu = 1 + hc / 4
    fuel = h("CO2", 298.15) + hc / 2 * h("H2O", 298.15) + heat
    before = fuel + nu * h("O2", T0) + (nu * (1 - y) / y * h("N2", T0) if y < 1 else 0)
    x, lo, hi = None, 1000.0, 5000.0
    p, x = equilibrium(2200.0, P, y, None, hc)
    for _ in range(50):
        T = (lo + hi) / 2
        p, x = equilibrium(T, P, y, None, hc)
        after = sum(v * h(k, T) for k, v in p.items()) / (p["CO2"] + p["CO"])
        lo, hi = (T, hi) if after < before else (lo, T)
    return T


def flame_complete(y, heat, T0=298.15):
    """Same, but products only CO2, H2O and N2 (no dissociation), temperature-dependent cp."""
    nn = 1.5 * (1 - y) / y

    def gain(T):
        return sum(m * (h(k, T) - h(k, T0)) for k, m in (("CO2", 1), ("H2O", 1), ("N2", nn)))
    lo, hi = 500.0, 5000.0
    for _ in range(60):
        T = (lo + hi) / 2
        lo, hi = (T, hi) if gain(T) < heat else (lo, T)
    return T


# [start: simple]
def flame_simple(y, heat, c_burnt, c_n2, T0=298.15):
    """T = T0 + heat / (C_burnt + 1.5 (1-y)/y c_N2): constant heat capacities, no dissociation."""
    return T0 + heat / (c_burnt + 1.5 * (1 - y) / y * c_n2)
# [end: simple]
