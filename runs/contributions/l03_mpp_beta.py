"""Reactome R-HSA-1299476 (PMIDs 18174896, 19453276). Follow
the matrix-facing beta precursor after presequence import. Assume
rapid folding after cleavage for this cohort. Each free PMPCA:PMPCB
is shared with COX4I1 leader inhibition and other precursor processing.
Keep existing heterodimer turnover. Primary hepatocyte half-lives
(PMID 29449567 Data 2 rows 3484-5) refer to individual chains.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_atp5f1b import beta
from runs.contributions.l03_timm23_sort import mpp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class BetaProcessing(Component):
    source = (
        "Assume one precursor per heterodimer. Borrow SORT capture "
        "1/(U T) and assume one T residence. Water and metal buffered."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * enzyme * precursor,
                    per_cycle=[move(1, precursor, occupied), spend(1, enzyme)])
    release = cycle(rate=cleavage * occupied,
                    per_cycle=[move(1, occupied, mature), form(1, enzyme), form(1, leader)],
                    publish_extent=True)


incoming = cell.stock(matrix, "imported_pre_atp5f1b", U)
bound = cell.stock(matrix, "mpp_pre_atp5f1b", U)
leader = cell.stock(matrix, "released_atp5f1b_presequence", U)
parts: tuple[Component, ...] = (
    BetaProcessing(enzyme=mpp, precursor=incoming, occupied=bound, mature=beta, leader=leader),
)
# With three precursor equivalents per head, COX4 leader inhibition
# delays ATPAF1 capture. Count occupied MPP in the enzyme inventory.
start: dict[Stock, Quantity] = {incoming: 0 * U, bound: 0 * U, leader: 0 * U}
