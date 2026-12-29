"""Extend the quenched rod pigment cohort through chromophore release.

Q9NYR8 reverse RHEA:25033. PMID 22621924, isolated mouse rods,
supports predominant outer segment reduction by RDH8 and inner
reduction by RDH12 after retinal escape. Keep outer retinol separate
from the inner pool. One opsin returns to the SPATA7-delivered cohort
per released retinal, available again only with further 11-cis supply.
Count chromophore in bound, free, reduced and escaped forms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_rho import inactive
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spata7 import outer
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RodReduction(Component):
    source = (
        "Assume release slower than quenching (2 T), 1/T reduction "
        "at unit RDH8 and NADPH in a dilute pulse and 0.1/T effective "
        "inward transfer. Assume rapid NADPH exchange through the "
        "connecting cilium. Buffer solvent and protons."
    )
    pigment: Stock = reads_amount(U)
    opsin: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.1 / T, nonnegative=True)
    unbind = cycle(rate=release * pigment,
                   per_cycle=[move(1, pigment, opsin), form(1, aldehyde)], publish_extent=True)
    reduce = cycle(rate=activity * enzyme * aldehyde * donor,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, donor, spent)], publish_extent=True)
    escape = flow(source=aldehyde, target=inner, rate=transit * aldehyde, publish_total=True)


active = cell.stock(cilium, "rod_outer_rdh8", U)
aldehyde = cell.stock(cilium, "all_trans_retinal", U)
alcohol = cell.stock(cilium, "all_trans_retinol", U)
parts: tuple[Component, ...] = (
    RodReduction(pigment=inactive, opsin=outer, aldehyde=aldehyde, alcohol=alcohol,
                 enzyme=active, donor=nadph, spent=nadp, inner=retinal),
    Access(pool=aldehyde).named("outer_retinal_access"),
    synthesis(active, 0 * U / T, source="Optional outer-segment RDH8 pulse."),
    degradation(active, 0.05 / T, source="Assume slow 20 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, aldehyde: 0 * U, alcohol: 0 * U}
