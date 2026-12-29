"""Q9Y3E5 RHEA:54448 PMID 14660562. Select an optional dropped
peptidyl-tRNA cohort accessible to outer membrane PTRH2 from the
cytosol. Access is a hypothesis. No matrix substrate, stalled ribosome
or RQC particle is consumed. Choose terminal Gln as a tracer of tRNA
reuse without claiming isoacceptor preference. Buffer water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_snat1 import trna
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropoffRecovery(Component):
    source = (
        "PMID 14660562. Borrow full-exposure PTRH1 encounter scale "
        "3/(U T) for accessible free substrate. Assume rapid departure "
        "of uncharged tRNA and no further chain processing."
    )
    enzyme: Stock = reads_amount(U)
    dropped: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(3 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * dropped,
                    per_cycle=[spend(1, dropped), form(1, chain), form(1, free)], publish_extent=True)


active = cell.stock(cytosol, "outer_membrane_ptrh2_accessible", U)
dropped = cell.stock(cytosol, "dropped_peptidyl_trna_gln", U)
chain = cell.stock(cytosol, "ptrh2_released_chain", U)
route = DropoffRecovery(enzyme=active, dropped=dropped, chain=chain, free=trna)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0.01 * U / T, source="Assume 0.1 U accessible enzyme."),
    degradation(active, 0.1 / T, source="Borrow PTRH1 10 T lifetime."),
)
# Exchange part of initial QARS1 free tRNA for dropped at fixed total
# Gln carriers. Each chain released restores one chargeable molecule.
start: dict[Stock, Quantity] = {active: 0.1 * U, dropped: 0 * U, chain: 0 * U}
