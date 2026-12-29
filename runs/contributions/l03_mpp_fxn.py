"""R-HSA-1299478. Human two-step mitochondrial FXN maturation
(PMID 18725397). Allow dissociation between cuts. Select mature
monomer for an additional finite pulse of FXN-deficient NIAUFX
partner sets. Basal delivery and retirement stay in l01_niaufx.
No conversion to storage oligomers is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import active
from runs.contributions.l03_mpp_beta import BetaProcessing
from runs.contributions.l03_timm23_sort import mpp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CompleteISC(Component):
    source = (
        "CPX-5641 per l01_niaufx. Assume independent occupancy "
        "of two sites, one T per vacant site at unit mature FXN."
    )
    vacant: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * association * vacant * mature,
                  per_cycle=[move(1, vacant, partial), spend(1, mature)])
    second = cycle(rate=association * partial * mature,
                   per_cycle=[move(1, partial, full), spend(1, mature)], publish_extent=True)


incoming, first, intermediate, second, mature, leader, fragment, vacant, partial = (
    cell.stock(matrix, name, U) for name in (
        "imported_pre_fxn", "mpp_pre_fxn", "intermediate_fxn", "mpp_intermediate_fxn",
        "mature_free_fxn", "released_fxn_leader", "released_fxn_second_fragment",
        "niaufx_lacking_both_fxn", "niaufx_lacking_one_fxn",
    )
)
# Borrow beta precursor residence for both cuts. Each additional
# active dimer costs four cuts and releases two of each fragment.
parts: tuple[Component, ...] = (
    BetaProcessing(enzyme=mpp, precursor=incoming, occupied=first, mature=intermediate,
                   leader=leader).named("first_fxn_cut"),
    BetaProcessing(enzyme=mpp, precursor=intermediate, occupied=second, mature=mature,
                   leader=fragment).named("second_fxn_cut"),
    CompleteISC(vacant=vacant, partial=partial, mature=mature, full=active),
)
start: dict[Stock, Quantity] = {
    pool: 0 * U for pool in (incoming, first, intermediate, second, mature, leader, fragment, vacant, partial)
}
