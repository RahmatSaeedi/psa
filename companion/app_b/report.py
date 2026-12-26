"""Turns a result of the simulator into lines a person can judge.

    from app_b.report import summary
    print("\n".join(summary(simulate(cycle))))
"""
import numpy as np

from psa.parameters import MOL_PER_NM3


# [start: normal]
def normal_flow(product, diameter):
    """Nm3/h of one pair of beds; product in mol/(s m2) of ONE bed."""
    area = np.pi / 4 * diameter**2
    return product * area * 3600 / MOL_PER_NM3
# [end: normal]


def warnings(r):
    """What must be read before any number of the result."""
    cy, out = r.cycle, []
    if cy.purity is None:
        out.append("product flow is YOUR INPUT; only the purity is a result")
    elif abs(r.purity - cy.purity) > 5e-4:
        out.append(f"purity {cy.purity:.3f} was not reached")
    if not r.steady:
        out.append(f"NOT steady after {r.halves} half cycles:"
                   f" T still moves {r.T_drift:.2f} K per cycle")
    if np.abs(r.closure).max() > 1e-6:
        out.append("moles are lost: the program has a fault")
    if cy.P_waste < 0.999 * cy.P_ambient:
        out.append("waste below ambient: a vacuum pump is in the energy")
    if cy.P_waste > 1.001 * cy.P_ambient:
        out.append("waste above ambient: is P_ambient that of your site?")
    return out


def summary(r):
    cy = r.cycle
    return [
        f"product   {normal_flow(r.product, cy.bed.diameter):7.1f} Nm3/h"
        f"   = {r.product:.3f} mol/(s m2)",
        f"purity    {100 * r.purity:7.2f} % O2, argon {100 * r.Ar:.2f} %",
        f"recovery  {100 * r.recovery:7.1f} %",
        f"bed size  {r.bed_size:7.1f} kg per Nm3/h",
        f"energy    {r.energy:7.2f} kWh/Nm3 (compression only)",
        f"pressure  {r.P_low / 1e5:7.2f} to {r.P_high / 1e5:.2f} bar",
        f"bed       {r.T_min - 273.15:7.0f} to {r.T_max - 273.15:.0f} C",
        f"half cycles {r.halves}, steady: {r.steady}",
        *("READ FIRST: " + s for s in warnings(r))]
