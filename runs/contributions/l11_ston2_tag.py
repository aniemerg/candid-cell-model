"""Vary optional transfer activity at equal loaded donor. Compare
SYT1 recapture and CUL3 activation. Count tagged and COP9-bound
STON2 in the NEDD8 balance. Retired keeps both chain and modifier
as unavailable equivalents until an explicit disposal route exists.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_ube2m import free, loaded
from runs.contributions.l11_ston2 import ston
from runs.contributions.l11_ston2_csn import tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StoninTagging(Component):
    source = (
        "R-HSA-8863727 PMID 21102408. Transfer enzyme unknown. "
        "Represent only a conditional transfer activity, testing "
        "whether it could draw on the shared charged UBE2M supply. "
        "No assignment of substrate specificity to a named ligase. "
        "Borrow CUL3 single-site transfer at unit catalyst. Assume "
        "twice basal STON2 retirement and two pools/T access while "
        "awaiting COP9. STON1 liver estimates do not set STON2 input."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    commitment = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    choice = share(modified, capacity=limit * modified, grant=proportional)
    attach = cycle(rate=activity * enzyme * donor * adaptor,
                   per_cycle=[spend(1, donor), form(1, spent), move(1, adaptor, modified)],
                   publish_extent=True)
    retire = flow(source=modified, target=retired, rate=commitment * modified, publish_total=True)


enzyme = cell.stock(cytosol, "unresolved_ston2_nedd8_transfer_activity", U)
retired = cell.stock(cytosol, "retired_nedd8_ston2", U)
parts: tuple[Component, ...] = (
    StoninTagging(enzyme=enzyme, donor=loaded, spent=free, adaptor=ston, modified=tagged, retired=retired),
    synthesis(enzyme, 0 * U / T, source="Unknown supply, optional activity pulse."),
    degradation(enzyme, 0.05 / T, source="Match 20 T free COP9 lifetime for comparison."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, retired: 0 * U}
