"""One bed, or two beds joined at their product ends: one time step.

The cells of two beds stand in one row:

    feed end A | 0 1 ... N-1 | product ends | N ... 2N-1 | feed end B

so the face in the middle is a valve and the equation for the pressure
stays tridiagonal. Unknowns in each cell: c (mol/m3 of gas, 3 gases),
q (mol/kg, 3 gases) and T (K, one temperature for gas and zeolite).

A step: (1) all coefficients from the old state; (2) one linear system
for the new pressures, which gives every flow; (3) moles and energy move
with these flows, and the zeolite takes up gas inside its own cell. What
leaves one cell enters the next, so moles and energy are conserved.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg.lapack import dgtsv

from . import physics as ph
from .parameters import CP, R, T_REF

HOLD = 0.95        # largest share of its gas a cell may lose in a step
AIM = 0.5          # the share the next step aims at


@dataclass
class Port:
    """A valve (size C) or a fixed flow between one cell and a vessel.
    Flows are per m2 of bed and positive into the bed."""
    cell: int
    P: float = 0.0                       # Pa in the vessel
    y: np.ndarray | None = None          # gas that comes in
    T: float = T_REF
    C: float = 0.0                       # mol/(s Pa m2)
    flow: float | None = None            # mol/(s m2): fixed flow
    way: int = 0                         # +1 only in, -1 only out
    soft: float = 0.0                    # Pa m2/mol, rise of P in the vessel
    moles: np.ndarray = field(default_factory=lambda: np.zeros(3))
    energy: float = 0.0                  # J/m2 through the port so far


def slopes(x, first):
    """Half the change across each cell, limited (superbee): zero at a
    peak, never beyond a neighbour. Zero at the ends of a bed."""
    d = x[..., 1:] - x[..., :-1]
    a, b = d[..., :-1], d[..., 1:]
    A, B = np.abs(a), np.abs(b)
    size = np.maximum(np.minimum(A, 2 * B), np.minimum(2 * A, B)) / 2
    out = np.zeros_like(x)
    out[..., 1:-1] = np.where(a * b > 0, np.sign(a) * size, 0)
    for j in first:                      # cells beside a valve
        out[..., j] = 0
    return out


class Column:
    def __init__(self, sorbent, bed, cells=30, beds=1, limited=True):
        self.s, self.bed, self.N, self.beds = sorbent, bed, cells, beds
        n = self.n = cells * beds
        self.dz = bed.length / cells
        self.limited = limited
        self.rho_b = (1 - bed.eps_b) * sorbent.pellet_density
        self.eps = bed.eps_b + (1 - bed.eps_b) * sorbent.eps_p
        self.heat = np.asarray(sorbent.heat)
        self.b0 = np.asarray(sorbent.b0)[:, None]
        self.HR = self.heat[:, None] / R
        self.first = [cells - 1, cells] if beds == 2 else []
        self.c = np.zeros((3, n))
        self.q = np.zeros((3, n))
        self.T = np.full(n, T_REF)
        self.J = np.zeros(n - 1)         # mol/(s m2) through inner faces
        self.link_moles = np.zeros(3)
        self.wall_heat = 0.0

    # ---- what the bed contains, per m2 of cross section --------------
    def fill(self, P, y, T):
        """Gas of one composition everywhere, zeolite in equilibrium."""
        self.T[:] = T
        p = np.asarray(y)[:, None] * np.broadcast_to(P, (self.n,))
        self.c[:] = p / (R * self.T)
        self.q[:] = ph.equilibrium(self.s, p, self.T)

    @property
    def P(self):
        return self.c.sum(axis=0) * R * self.T

    @property
    def y(self):
        return self.c / self.c.sum(axis=0)

    def moles(self):
        return (self.eps * self.c + self.rho_b * self.q).sum(1) * self.dz

    def energy(self):
        """J/m2. Gas: h - RT. Adsorbed: enthalpy of the gas minus Q."""
        th = self.T - T_REF
        gas = self.eps * (CP @ self.c * th - self.c.sum(0) * R * self.T)
        solid = self.rho_b * (self.s.cp * th + CP @ self.q * th
                              - self.heat @ self.q)
        return (gas + solid).sum() * self.dz

    # ---- one step ----------------------------------------------------
    def step(self, dt, ports, link=0.0, ring=0.0):
        """Advance by dt or less; returns (time advanced, next dt).
        link: valve size between the product ends of the two beds;
        ring: the same between their feed ends."""
        s, dz, eps, rho_b = self.s, self.dz, self.eps, self.rho_b
        c, q, T, N = self.c, self.q, self.T, self.N
        ct = c.sum(0)
        RT = R * T
        P = ct * RT
        y = c / ct
        rho = ph.mass_density(c)

        # velocity in the cells, from the last step
        Jc = np.zeros(self.n)
        Jc[:-1] += 0.5 * self.J
        Jc[1:] += 0.5 * self.J
        u = Jc / ct

        # equilibrium as q* = a c, and the rate k = supply / (rho_p a)
        b = self.b0 * np.exp(self.HR / T)
        a = s.qmax * b * RT / (1 + (b * c).sum(0) * RT)
        if s.fixed_k is None:
            k = ph.transfer(s, self.bed.eps_b, u, P, T, rho) \
                / (s.pellet_density * a)
        else:
            k = np.asarray(s.fixed_k)[:, None]

        # faces between cells: conductance g, J = g (P_left - P_right)
        uf = self.J / (0.5 * (ct[1:] + ct[:-1]))
        mob = ph.ergun_mobility(s, self.bed, np.append(uf, 0.0), T, rho)[:-1]
        left = P[:-1] >= P[1:]
        g = mob / dz * np.where(left, ct[:-1], ct[1:])
        D = ph.dispersion(s, self.bed, u, P, T)
        mix = self.bed.eps_b * 0.5 * (D[1:] + D[:-1]) \
            * 0.5 * (ct[1:] + ct[:-1]) / dz
        lam = (self.bed.conduct + 0.5 * s.d_p * 0.5 * np.abs(self.J) * (
            CP @ (y[:, 1:] + y[:, :-1]))) / dz
        if self.beds == 2:
            g[N - 1] = ph.conductance(link, P[N - 1], P[N])
            mix[N - 1] = lam[N - 1] = 0
        if self.limited:
            # nu = share of the gas that leaves in this step. The factor
            # keeps every mole fraction positive up to nu = 1.
            nu = np.abs(Jc) / ct * dt / (dz * eps)
            half = np.clip((1 - nu) / (nu + 1e-9), 0, 1)
            sy = slopes(y, self.first) * half
            sT = slopes(T, self.first)
            yL, yR = (y + sy)[:, :-1], (y - sy)[:, 1:]
            yL, yR = yL / yL.sum(0), yR / yR.sum(0)
            TL, TR = (T + sT)[:-1], (T - sT)[1:]
        else:
            yL, yR, TL, TR = y[:, :-1], y[:, 1:], T[:-1], T[1:]
        spread = mix * (y[:, :-1] - y[:, 1:])     # mol/(s m2), sum is 0
        conduct = lam * (T[:-1] - T[1:])
        g_ring = ph.conductance(ring, P[0], P[-1]) if ring else 0.0
        g_port = [0.0 if p.flow is not None else self._open(p, P[p.cell])
                  for p in ports]
        # a small vessel fills while the step lasts, which slows the flow
        g_port = [gp / (1 + gp * p.soft * dt) for gp, p in zip(g_port, ports)]

        while True:
            # q_new = q + f (a c_new - q), and in the cell
            # c_new = (M + inflow dt/dz) / G
            kap = k * dt
            f = 1 - np.exp(-kap)       # exact for a constant q*
            G = eps + rho_b * f * a
            M = eps * c + rho_b * f * q
            M[:, :-1] -= dt / dz * spread
            M[:, 1:] += dt / dz * spread
            w = RT * dt / dz / G                  # Pa per mol/(s m2)
            for attempt in range(4):
                yf = np.where(left, yL, yR)
                out = (w[:, :-1] * yf).sum(0) * g       # row of left cell
                into = (w[:, 1:] * yf).sum(0) * g       # row of right cell
                dia = np.ones(self.n)
                dia[:-1] += out
                dia[1:] += into
                rhs = (M / G).sum(0) * RT
                for p, gp in zip(ports, g_port):
                    j = p.cell
                    if p.flow is not None:
                        yin = p.y if p.flow > 0 else y[:, j]
                        rhs[j] += (w[:, j] @ yin) * p.flow
                    elif gp:
                        yin = p.y if p.P > P[j] else y[:, j]
                        W = (w[:, j] @ yin) * gp
                        dia[j] += W
                        rhs[j] += W * p.P
                if g_ring:
                    P_new, y_ring = self._ring(dia, into, out, rhs, w,
                                               g_ring, y, P)
                else:
                    P_new = dgtsv(-into, dia, -out, rhs)[3]
                dP = P_new[:-1] - P_new[1:]
                wrong = (dP >= 0) != left
                J = g * dP
                back = [i for i, p in enumerate(ports) if g_port[i]
                        and p.way * (p.P - P_new[p.cell]) < 0]
                for i in back:           # a check valve closes
                    g_port[i] = 0.0
                if not back and not (wrong & (np.abs(J) * dt > 1e-3 * dz
                                              * eps * ct[1:])).any():
                    break
                left = dP >= 0
            # flows of the ports, and gas that leaves each cell
            Jp = [p.flow if p.flow is not None else gp * (p.P - P_new[p.cell])
                  for p, gp in zip(ports, g_port)]
            Jr = g_ring * (P_new[0] - P_new[-1])
            leave = np.zeros(self.n)
            leave[:-1] += np.maximum(J, 0) + mix
            leave[1:] += mix - np.minimum(J, 0)
            for p, x in zip(ports, Jp):
                leave[p.cell] -= min(x, 0)
            leave[0] += max(Jr, 0)
            leave[-1] -= min(Jr, 0)
            courant = (leave / ct).max() * dt / (dz * eps)
            if courant <= HOLD or dt < 1e-7:
                break
            dt *= 0.5 / courant

        # moles and energy with these flows
        F = J * yf
        Tf = np.where(left, TL, TR)
        H = J * (CP @ yf) * (Tf - T_REF) + conduct
        gain = np.zeros((3, self.n))
        heat = np.zeros(self.n)
        gain[:, :-1] -= F
        gain[:, 1:] += F
        heat[:-1] -= H
        heat[1:] += H
        if self.beds == 2:
            self.link_moles += dt * F[:, N - 1]
        for p, x in zip(ports, Jp):
            j = p.cell
            yin, Tin = (p.y, p.T) if x > 0 else (y[:, j], T[j])
            h = x * (CP @ yin) * (Tin - T_REF)
            gain[:, j] += x * yin
            heat[j] += h
            p.moles += dt * x * yin
            p.energy += dt * h
        if g_ring:
            src = 0 if Jr > 0 else -1
            h = Jr * (CP @ y_ring) * (T[src] - T_REF)
            gain[:, 0] -= Jr * y_ring
            gain[:, -1] += Jr * y_ring
            heat[0] -= h
            heat[-1] += h
        if self.bed.wall_h:
            qw = 4 * self.bed.wall_h / self.bed.diameter \
                * (self.bed.wall_T - T) * dz
            heat += qw
            self.wall_heat += dt * qw.sum()

        th = T - T_REF
        E = eps * (CP @ c * th - ct * RT) + rho_b * (
            (s.cp + CP @ q) * th - self.heat @ q) + dt / dz * heat
        c_new = (M + dt / dz * gain) / G
        q_new = q + f * (a * c_new - q)
        ct = c_new.sum(0)
        cap = eps * (CP @ c_new - R * ct) + rho_b * (s.cp + CP @ q_new)
        th = (E + eps * ct * R * T_REF + rho_b * (self.heat @ q_new)) / cap
        self.c, self.q, self.T, self.J = c_new, q_new, T_REF + th, J
        return dt, min(1.5 * dt, AIM * dt / max(courant, 1e-9))

    def _open(self, p, P):
        if p.C == 0 or (p.way > 0 and p.P <= P) or (p.way < 0 and p.P >= P):
            return 0.0
        return ph.conductance(p.C, p.P, P)

    def _ring(self, dia, into, out, rhs, w, g, y, P):
        """The same system with the feed ends joined too: two more
        entries, treated as a rank-one change (Sherman-Morrison)."""
        yr = y[:, 0] if P[0] > P[-1] else y[:, -1]
        col = np.zeros(self.n)
        col[0], col[-1] = g * (w[:, 0] @ yr), -g * (w[:, -1] @ yr)
        x = dgtsv(-into, dia, -out, np.column_stack([rhs, col]))[3]
        z, v = x[:, 0], x[:, 1]
        return z - v * (z[0] - z[-1]) / (1 + v[0] - v[-1]), yr


def start(column, P, y, T):
    column.fill(P, y, T)
    return column
