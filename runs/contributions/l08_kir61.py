"""Q15842 RHEA:29463. Optional vascular surface KATP complex.
PDB 7MIT and PMC13648608 support Kir6.1 with SUR2B and nucleotide
control. Use four of each chain per assembled channel. Represent
the MgADP-supported branch only. Omit direct MgATP stimulation and
ATP-linked translocation. ATP binding at the pore limits activation.

At fixed total adenylates compare Na/K pump work and K passage
with or without SUR2B supply. Each K entering the bath leaves cytosol.
Gating reads free nucleotides without appreciable depletion in a
sparse stable channel cohort. No new protein synthesis or retirement.

O60706. doi:10.1161/CIRCEP.119.007322 supports cardiac
SUR2A/Kir6.2 octamers. Choose that alternative instead of the
vascular cohort in a ventricular-like pulse. Compare ATP use by
the Na/K pump and potassium loss at equal total assembled channel.
Each SUR chain can hydrolyze ATP to ADP and Pi independently of
K conduction. Return the products to the shared cytosol.
"""

from runs.contributions.l10_nak import phosphate_c
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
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


class SurHydrolysis(Component):
    source = (
        "doi:10.1111/j.1742-4658.2010.07675.x full-length SUR2A/B "
        "MgATP Km 373 and 38 micromolar at assumed 1 mM/U. Preserve "
        "6.1:2.3 relative turnover from rates in 10^-3/s. Choose 0.01/T "
        "per assembled SUR2A as slow versus gating, no absolute T mapping. "
        "Assume all four SUR active regardless of gate. Buffer Mg and water."
    )
    a_closed: Stock = reads_amount(U)
    a_open: Stock = reads_amount(U)
    b_closed: Stock = reads_amount(U)
    b_open: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    speed = parameter(0.01 / T, nonnegative=True)
    km_a = parameter(0.373 * U, within=(0.001, 1000))
    km_b = parameter(0.038 * U, within=(0.001, 1000))
    cardiac = cycle(
        rate=4 * speed * (a_closed + a_open) * atp / (km_a + atp),
        per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    vascular = cycle(
        rate=4 * speed * (2.3 / 6.1) * (b_closed + b_open) * atp / (km_b + atp),
        per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


class CardiacKatp(VascularKatp):
    source = (
        "Assume matched assembly and MgADP-dependent opening for "
        "the SUR2A and SUR2B comparison. Select the ADP-driven "
        "branch as in the vascular cohort, omitting basal opening."
    )


kir62 = cell.stock(cytosol, "available_kir62", U)
sur2a = cell.stock(cytosol, "available_sur2a", U)
a_closed = cell.stock(cytosol, "surface_sur2a_kir62_closed", U)
a_open = cell.stock(cytosol, "surface_sur2a_kir62_open", U)
kir = cell.stock(cytosol, "available_kir61", U)
sur = cell.stock(cytosol, "available_sur2b", U)
closed = cell.stock(cytosol, "surface_sur2b_kir61_closed", U)
opened = cell.stock(cytosol, "surface_sur2b_kir61_open", U)
route = VascularKatp(kir=kir, sur=sur, closed=closed, opened=opened, atp=atp_c, adp=adp_c,
                     inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    CardiacKatp(kir=kir62, sur=sur2a, closed=a_closed, opened=a_open, atp=atp_c, adp=adp_c,
                inside=potassium_in, outside=potassium_out),
    SurHydrolysis(a_closed=a_closed, a_open=a_open, b_closed=closed, b_open=opened,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (kir, sur, closed, opened, kir62, sur2a, a_closed, a_open)
}
