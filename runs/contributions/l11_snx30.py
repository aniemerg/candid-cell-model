"""An optional SNX4–SNX30 contribution to ATG9A redistribution.

Follow an illustrative endosomal cohort and one unit of assembly sites.
Neither the underlying organelle abundance nor an absolute timescale is known.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import protein_turnover
from runs.contributions.l12_wash import detached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Atg9Sorting(Component):
    source = (
        "R03 CPX-26717 roster 1:1 (ECO:0000353), Description: proposed "
        "ATG9A export from recycling endosomes. See PMC7888711 "
        "for SNX4 recycling. PMC7375690 Fig 5E,F reports "
        "similar GFP-ATG5 lifetimes (~2.5 min) in control and SNX30-depleted "
        "cells and implicates SNX4-SNX7. Keep parallel export dominant. "
        "Test a smaller SNX30 term, using detached early endosomal tubules "
        "as a proxy for available carriers. This coupling is hypothetical. "
        "Pool retrieval of mobilized ATG9A into a first-order return."
    )
    sorter: Stock = reads_amount(U)
    carriers: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    other = parameter(0.5 / T, nonnegative=True)
    assist = parameter(0.25 / (U * U * T), nonnegative=True)
    retrieval = parameter(0.3 / T, nonnegative=True)
    mobilize = flow(
        source=resident, target=mobile,
        rate=(other + assist * sorter * carriers) * resident, publish_total=True,
    )
    retrieve = flow(source=mobile, target=resident, rate=retrieval * mobile, publish_total=True)


class AssemblySites(Component):
    source = (
        "PMC7375690, ATG9A mobilization and autophagosome assembly. "
        "Assume mobile ATG9A supports progression of a finite site cohort "
        "under constant demand. Report cumulative assembly only. ATG9A is "
        "retained, lipid transfer and scramblase chemistry are implicit. "
        "Rates chosen for partial redistribution and assembly over 4 T. "
        "No conversion of punctum lifetimes to rate constants."
    )
    mobile: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    progression = parameter(0.4 / (U * T), nonnegative=True)
    assemble = flow(source=pending, target=completed, rate=progression * mobile * pending)


sorter = cell.stock(cytosol, "endosomal_snx4_snx30", U)
resident = cell.stock(cytosol, "endosomal_atg9a", U)
mobile = cell.stock(cytosol, "mobile_atg9a", U)
pending = cell.stock(cytosol, "pending_autophagosome_sites", U)
completed = cell.stock(cytosol, "completed_autophagosome_sites", U)
sorting = Atg9Sorting(sorter=sorter, carriers=detached, resident=resident, mobile=mobile)
sites = AssemblySites(mobile=mobile, pending=pending, completed=completed)
supply = protein_turnover.synthesis(
    sorter, 0.1 * U / T, source="Assume assembled endosomal supply balances loss at 1 U.",
)
loss = protein_turnover.degradation(
    sorter, 0.1 / T, source="Assumed 10 T mean residence for the assembled sorter cohort.",
)
parts: tuple[Component, ...] = (supply, loss, sorting, sites)
start: dict[Stock, Quantity] = {
    sorter: 1 * U, resident: 1 * U, mobile: 0 * U, pending: 1 * U, completed: 0 * U,
}
