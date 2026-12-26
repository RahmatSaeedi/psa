"""Everything the simulator is told: gas, adsorbent, bed and cycle.

SI units everywhere: Pa, K, mol, m, s, kg. Loadings are in mol/kg, which
is the same number as mmol/g. Gases are always in the order N2, O2, Ar.
README.md lists the source of every number.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from bookdata import constant

R = constant("gas_constant")                    # J/(mol K)
T_REF = 298.15                                  # K, zero of enthalpy
P_ATM = 101325.0                                # Pa
MOL_PER_NM3 = P_ATM / (R * 273.15)              # dry gas, 0 C, 1 atm
N2, O2, AR = 0, 1, 2
AIR = np.array([constant("air_nitrogen"), constant("air_oxygen"),
                constant("air_argon")])
AIR = AIR / AIR.sum()
MOLAR_MASS = np.array([28.0134, 31.9988, 39.948]) / 1000    # kg/mol
CP = np.array([constant("heat_capacity_n2"),    # J/(mol K), 25 C
               constant("heat_capacity_o2"),
               constant("heat_capacity_ar")])


@dataclass(frozen=True)
class Sorbent:
    """Zeolite: extended Langmuir, one qmax, b = b0 exp(Q / RT)."""
    qmax: float = constant("lilsx_saturation")          # mol/kg
    b0: tuple = (constant("lilsx_n2_b0") / 1000,        # 1/Pa
                 constant("lilsx_o2_b0") / 1000,
                 constant("lilsx_o2_b0") / 1000)        # Ar as O2
    heat: tuple = (constant("lilsx_n2_heat"),           # J/mol
                   constant("lilsx_o2_heat"),
                   constant("lilsx_o2_heat"))           # Ar as O2
    cp: float = constant("lilsx_heat_capacity") * 1000  # J/(kg K)
    pellet_density: float = constant("psa_pellet_density")  # kg/m3
    eps_p: float = constant("psa_pellet_porosity")
    d_p: float = constant("psa_pellet_diameter")            # m
    pore_radius: float = constant("psa_pore_radius")        # m
    tortuosity: float = constant("psa_tortuosity")
    fixed_k: tuple | None = None        # 1/s; None = calculated


LILSX = Sorbent()


@dataclass(frozen=True)
class Bed:
    """One adsorber."""
    length: float = 1.2                 # m
    diameter: float = 0.5               # m
    eps_b: float = constant("psa_bed_porosity")
    peclet: float = constant("psa_peclet")       # d_p v / D_ax, fast flow
    conduct: float = constant("psa_bed_conductivity")   # W/(m K), axial
    wall_h: float = 0.0                 # W/(m2 K); 0 = adiabatic
    wall_T: float = 298.15              # K
    ergun: float = 1.0                  # multiplies the pressure drop

    @property
    def area(self):
        return np.pi / 4 * self.diameter**2


@dataclass(frozen=True)
class Cycle:
    """Two beds, half a cycle apart. One half cycle has three parts:

    equalise    t_eq   the beds are joined (0 = classic Skarstrom)
    pressurise  t_pr   one bed takes feed, the other is blown down
    adsorb      t_ad   one bed makes product, the other is purged

    Valve sizes are sonic conductances per area of bed, mol/(s Pa m2):
    choked flow = size x area x upstream pressure.
    """
    sorbent: Sorbent = LILSX
    bed: Bed = field(default_factory=Bed)
    t_eq: float = 3.0
    t_pr: float = 7.0
    t_ad: float = 33.0
    P_feed: float = 6.0e5               # Pa, air receiver
    P_waste: float = P_ATM              # Pa, below ambient for VPSA
    P_ambient: float = P_ATM            # Pa
    T_feed: float = 298.15              # K
    y_feed: tuple = tuple(AIR)
    feed_flow: float | None = None      # mol/(s m2): compressor, no valve
    product_flow: float = 1.9           # mol/(s m2 of one bed), constant
    purity: float | None = None         # if set, product_flow is adjusted
    C_feed: float = 5.0e-5
    C_waste: float = 1.2e-4
    C_product: float = 3.0e-5
    C_purge: float = 2.0e-6
    C_eq: float = 6.0e-5
    C_backfill: float = 0.0             # product back into the bed, t_pr
    eq_at_feed_end: bool = False
    leak_feed: float = 0.0              # share of the open valve that
    leak_waste: float = 0.0             # stays open when it is closed
    leak_link: float = 0.0              # (share of C_purge)
    tank: float = 2.0                   # tank volume / volume of one bed
    # energy: for the specific energy only, no effect on the beds
    stages: int = 1
    efficiency: float = constant("psa_compressor_efficiency")
    P_extra: float = 0.5e5              # Pa lost before the receiver

    @property
    def t_cycle(self):
        return 2 * (self.t_eq + self.t_pr + self.t_ad)


def pressure_at_altitude(h):
    """Pressure (Pa) of the standard atmosphere at h metres (to 11 km)."""
    return P_ATM * (1 - 2.25577e-5 * h)**5.25588
