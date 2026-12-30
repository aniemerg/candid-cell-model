"""Q9H479 GO:0102193 EXP 683568. Isolate FN3K, excluding FN3K-RP.
PMC1133924 discusses overlapping kinase routes in human erythrocytes.
PMID 15705060, plant enzyme study, reports spontaneous decomposition
of ribulosamine 3-phosphates with approximately 30 min half-life at
37 C. Borrow product chemistry only. No conversion of T to minutes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibulosamineRepair(Component):
    source = (
        "Count protein lysine sites. Use one ATP per site and delay phosphate "
        "return until the sugar fragment separates. Assume 1 T kinase time "
        "at unit inputs and 1 T intermediate half-life to resolve both steps."
    )
    kinase: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    decay = parameter(0.693147 / T, nonnegative=True)
    tag = cycle(rate=activity * kinase * damaged * atp,
                per_cycle=[move(1, damaged, marked), move(1, atp, adp)], publish_extent=True)
    split = cycle(rate=decay * marked,
                  per_cycle=[move(1, marked, restored), form(1, fragment), form(1, pi)])


active, damaged, marked, restored, fragment = (
    cell.stock(cytosol, s, U) for s in ("active_fn3k", "ribulosyl_lysine", "phosphoribulosyl_lysine",
                                       "repaired_lysine", "deoxypentosone")
)
repair = RibulosamineRepair(kinase=active, damaged=damaged, marked=marked, restored=restored,
                            fragment=fragment, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Effective replenishment in a nucleated cell.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime like NAXD.")
parts: tuple[Component, ...] = (repair, supply, loss)
# No added damaged cohort by default.
start: dict[Stock, Quantity] = {active: 1 * U, damaged: 0 * U, marked: 0 * U, restored: 0 * U, fragment: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l12_fn3k_active_access"),
)
