"""Q15842 RHEA:29463. Optional vascular surface KATP complex.
PDB 7MIT and PMC13648608 support Kir6.1 with SUR2B and nucleotide
control. Use four of each chain per assembled channel. Represent
the MgADP-supported branch only. Omit direct MgATP stimulation and
SUR2B ATPase. ATP binding at the pore limits activation.

At fixed total adenylates compare Na/K pump work and K passage
with or without SUR2B supply. Each K entering the bath leaves cytosol.
Gating reads free nucleotides without appreciable depletion in a
sparse stable channel cohort. No new protein synthesis or retirement.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l11_abcc8 import potassium_in, potassium_out, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VascularKatp(Component):
    source = (
        "Assume one T assembly from a complete set of chains, and "
        "rapid nucleotide binding with buffered Mg and lipid. Borrow "
        "SUR1 1 U midpoints, 1/T opening and closure, and outward "
        "permeability under fixed permissive voltage."
    )
    kir: Stock = reads_amount(U)
    sur: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(1 / (16 * U * T), nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    passage = parameter(0.1 / (U * T), nonnegative=True)
    _signal = adp / (adp + 1 * U) / (1 + atp / (1 * U))
    assemble = cycle(rate=assembly * kir * sur,
                     per_cycle=[spend(4, kir), spend(4, sur), form(1, closed)], publish_extent=True)
    gate = flow(source=closed, target=opened, rate=opening * closed * _signal)
    close = flow(source=opened, target=closed, rate=closure * opened)
    efflux = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


kir = cell.stock(cytosol, "available_kir61", U)
sur = cell.stock(cytosol, "available_sur2b", U)
closed = cell.stock(cytosol, "surface_sur2b_kir61_closed", U)
opened = cell.stock(cytosol, "surface_sur2b_kir61_open", U)
route = VascularKatp(kir=kir, sur=sur, closed=closed, opened=opened, atp=atp_c, adp=adp_c,
                     inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {kir: 0 * U, sur: 0 * U, closed: 0 * U, opened: 0 * U}
