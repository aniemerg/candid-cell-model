"""PMID 34023904, human SANS localization and transfer. PMID
26912367 places PRPF31 in the tri-particle. Resolve one available
SANS per departing U4/U6.U5 without assuming isolated PRPF31
binding. The U4 already includes PRPF31, explicitly acquired in
l04_u4_snu13 for supplemental U4. Preserve basal unassisted release
and allow rapid SANS return after delivery. No ATP cost assigned.

At matched SART3 compare increasing PRPF31 supply at low and unit
SANS for queued particles and PRP28 use. Count transit once in SANS,
PRPF31, U4, U6 and U5 totals. The original free cohort excludes any
additional cytosolic SANS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_u46 import retained, tri
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ParticleTransfer(Component):
    source = (
        "Keep basal 5 T residence. Assume 0.5 T transit. At constant "
        "1 U SANS the mean delay (1 + 1.6/2)/(0.2 + 1.6) remains 1 T."
    )
    factor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    basal = parameter(0.2 / T, nonnegative=True)
    facilitated = parameter(1.6 / (U * T), nonnegative=True)
    transfer = parameter(2 / T, nonnegative=True)
    release = flow(source=assembled, target=mobile, rate=basal * assembled, publish_total=True)
    depart = cycle(rate=facilitated * factor * assembled,
                   per_cycle=[move(1, assembled, transit), spend(1, factor)])
    deliver = cycle(rate=transfer * transit,
                    per_cycle=[move(1, transit, mobile), form(1, factor)], publish_extent=True)


sans = cell.stock(nucleus, "available_ush1g", U)
transit = cell.stock(nucleus, "sans_prpf31_tri_transit", U)
parts: tuple[Component, ...] = (
    Access(pool=retained).named("cajal_tri_access"),
    ParticleTransfer(factor=sans, assembled=retained, transit=transit, mobile=tri),
)
start: dict[Stock, Quantity] = {sans: 1 * U, transit: 0 * U}
