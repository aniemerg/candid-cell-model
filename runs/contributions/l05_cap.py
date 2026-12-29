"""Competing cap partners on an optional eIF4E-bound MAP1B cohort.

CPX-2349 Description (ECO:0005547, inferred) motivates exclusive eIF4G
and CYFIP1-FMRP occupancy. Napoli et al., Cell 2008, PMID 18805096,
Fig 4 and translation experiments: Map1b mRNA associates with CYFIP1
in mouse brain and MAP1B synthesis rises with less CYFIP1. Borrow that
target and direction for a human cytosolic comparison. No neuron-specific
rates or ACTB targeting assumed. Keep eIF4E attached, hold messages stable
and recycle one partner unit per cap. Ignore elongation time differences.

Assume equal affinity so relative supplies alone bias competition.
At 1 U available partner, binding takes about 0.5 T and residence 2 T
to allow release and rebinding within 4 T. The 5/T shared cap ceiling
is a synthetic throughput limit. Closed partner pools omit turnover.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapAccess(Component):
    source = "CPX-2349. Both partners draw on the same unoccupied caps."
    cap: Stock = reads_amount(U)
    ceiling = parameter(5 / T, nonnegative=True)
    access = share(cap, capacity=ceiling * cap, grant=proportional)


class CapPartner(Component):
    source = "CPX-2349. Pool CYFIP1-FMRP as a single competing partner."
    cap: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * cap * partner,
        per_cycle=[spend(1, cap), spend(1, partner), form(1, occupied)],
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, partner), form(1, cap)],
    )


cap = cell.stock(cytosol, "map1b_eif4e", U)
scaffold = cell.stock(cytosol, "eif4g_available", U)
repressor = cell.stock(cytosol, "cyfip1_fmrp", U)
licensed = cell.stock(cytosol, "map1b_eif4g_cap", U)
blocked = cell.stock(cytosol, "map1b_cyfip1_cap", U)
engaged = cell.stock(cytosol, "map1b_ribosomes", U)
product = cell.stock(cytosol, "map1b_product", U)
permit = CapPartner(cap=cap, partner=scaffold, occupied=licensed).named("map1b_permit")
repress = CapPartner(cap=cap, partner=repressor, occupied=blocked).named("map1b_repress")
translate = tr.Translation(
    message=licensed, free=tr.free, engaged=engaged, product=product,
).named("translate_map1b")
parts: tuple[Component, ...] = (CapAccess(cap=cap), permit, repress, translate)
# Illustrative free partners. Add templates only in the supplied cohort.
start: dict[Stock, Quantity] = {
    cap: 0 * U, scaffold: 1 * U, repressor: 1 * U, licensed: 0 * U, blocked: 0 * U,
    engaged: 0 * U, product: 0 * U,
}
