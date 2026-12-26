"""Chapter 32: bed support, screen, gas distribution, tolerance chains and fillet welds.

SI units inside, except where a name ends in _mm or the note says N, mm, MPa.
numbers32.py prints the numbers of the chapter.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402
from ch06 import gasflow as gas  # noqa: E402

G0 = constant("standard_gravity")
NU, YOUNG = constant("fat_steel_poisson"), constant("fat_steel_young")
C1, C2, CN = constant("screen_loss_c1"), constant("screen_loss_c2"), constant("screen_loss_n")


# ---- load on the support --------------------------------------------------
def gradient(u, rho, mu, dp):
    """The two terms of the Ergun equation, Pa/m."""
    return gas.ergun(u, rho, mu, dp)


# [start: outflow]
def outflow_drop(U, rho, mu, dp, L):
    """Pressure lost in a bed whose flow grows evenly from 0 at the closed end
    to U at the outlet. Integral of a u + b u^2 with u = U s/L."""
    linear, square = gradient(U, rho, mu, dp)
    return L * (linear / 2 + square / 3)
# [end: outflow]


def janssen(weight, L, D, k, mu_w, extra=0.0):
    """Vertical stress on the support when the wall carries friction.
    weight in N/m3, extra = other body force (pressure gradient) in N/m3."""
    lam = D / (4 * k * mu_w)
    return (weight + extra) * lam * (1 - math.exp(-L / lam)), lam


# ---- plate and beam (N, mm, MPa) --------------------------------------------
def ligament(hole, pitch):
    return (pitch - hole) / pitch


# [start: plate]
def plate_stress(p, a, t, eta=1.0):
    """Largest stress of a round plate, freely supported at radius a, load p (MPa)."""
    return 3 * (3 + NU) / 8 * p * a**2 / t**2 / eta


def plate_thickness(p, a, S, eta=1.0):
    return a * math.sqrt(3 * (3 + NU) / 8 * p / (eta * S))
# [end: plate]


def plate_deflection(p, a, t, young=YOUNG):
    D = young * t**3 / (12 * (1 - NU**2))
    return (5 + NU) / (1 + NU) * p * a**4 / (64 * D)


def strip_stress(p, span, t, eta=1.0):
    """Strip of a plate over two supports: M = p s^2/8 per width, W = t^2/6."""
    return 6 * p * span**2 / 8 / t**2 / eta


def beam_stress(p, gap, length, b, h):
    return 6 * p * gap * length**2 / 8 / (b * h**2)


def beam_deflection(p, gap, length, b, h):
    return 5 * p * gap * length**4 / (384 * YOUNG * b * h**3 / 12)


def strip_deflection(p, span, t, eta=1.0):
    """The same relation for a strip of unit width; the stiffness E I per width
    is that of a plate, reduced by the ligament (an estimate)."""
    stiff = eta * YOUNG * t**3 / (12 * (1 - NU**2))
    return 5 * p * span**4 / (384 * stiff)


def corroded_ligament(hole, pitch, loss):
    """Ligament efficiency when the wall of every hole has lost `loss`."""
    return ligament(hole + 2 * loss, pitch)


# ---- screen -----------------------------------------------------------------
def open_screen(w, d):
    return (w / (w + d))**2


def open_plate(hole, pitch):
    return math.pi / (2 * math.sqrt(3)) * (hole / pitch)**2


def screen_loss(phi, re):
    """Loss coefficient on the approach velocity, plain weave (Azizi 2019)."""
    return (1 - phi**2) / phi**2 * (C1 / re**CN + C2)


def hole_loss(phi, cc):
    """Contraction to cc phi, then Borda expansion; on the approach velocity."""
    return (1 / (cc * phi) - 1)**2


def throat_of_three(ball):
    """Largest ball that passes between three touching balls."""
    return (2 / math.sqrt(3) - 1) * ball


def throat_of_four(ball):
    """Largest ball that passes between four touching balls in a square."""
    return (math.sqrt(2) - 1) * ball


def blocked_screen(f, u, rho, mu, wire, open_s, open_p):
    """Loss (Pa) of a screen with the part f closed: the correlation itself at
    the higher velocity, not the square law."""
    uh = u / open_p / (1 - f)
    return screen_loss(open_s, rho * uh * wire / mu) * rho * uh**2 / 2


def head_free(D, level):
    """Volume of a 2:1 head above a level surface `level` over the tangent line:
    slices pi (D/2)^2 (1 - z^2/(D/4)^2) from z = level to D/4."""
    x = level / (D / 4)
    return math.pi * D**3 / 16 * (2 / 3 - x + x**3 / 3)


# ---- distribution --------------------------------------------------------------
def extra_velocity(extra, u, rho, mu, dp, L):
    """Exact velocity where the inlet pressure is higher by `extra`."""
    a, b = gradient(1.0, rho, mu, dp)
    drop = L * (a * u + b * u * u) + extra
    return (-a + math.sqrt(a * a + 4 * b * drop / L)) / (2 * b)


def jet(v, d, z, half_angle):
    """Mean velocity and diameter of a free jet (cone) after the distance z."""
    dj = d + 2 * z * math.tan(math.radians(half_angle))
    return v * d / dj, dj


# ---- tolerances --------------------------------------------------------------
def worst(ts):
    return sum(ts)


def rss(ts):
    return math.sqrt(sum(t * t for t in ts))


def tape_free(gap, squeeze):
    """Least free thickness of a soft tape that still touches in the deepest gap:
    squeeze * t0 >= gap; squeeze = part of t0 that it may lose where it is pressed most."""
    return gap / squeeze


# ---- fillet weld (N, mm) ------------------------------------------------------
def throat(z):
    return z / math.sqrt(2)


def ring_weld(p, D, e, h, a):
    """Load per length f, moment per length m, and stresses of the ring weld:
    two fillets a distance h apart, and one fillet alone."""
    f = p * D / 4
    m = f * e
    two = math.hypot(f / (2 * a), m / (h * a))
    one = f / a + 6 * m / a**2
    return f, m, two, one


def ring_bending(m, h):
    """Ring of thickness h as a cantilever strip, moment m per length."""
    return 6 * m / h**2
