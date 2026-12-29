"""A second, MRPL11-limited 16S cohort upstream of MTERF4.

Q9Y3B7 GO:0005762 and GO:0070180. Human UniProt Q9Y3B7, 39S composition
and uL11m assignment. Assume one uL11m per 16S scaffold and require it
before entry into the l06_mterf4 cohort. Timing relative to other subunits
is a simplification. Its existing immature stock already includes MRPL11.
For an isolated comparison set that starting stock to zero, supply MTERF4
and vary the MRPL11 message. Track mature_large, not peptide output from
routes still assuming surplus large subunits. Both messages use the same
cytosolic ribosome capacity, so more template also changes competition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l06_mterf4 import immature
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LargeSubunitEntry(Component):
    source = (
        "Borrow MRPS10 effective import of 0.7/T and assume assembly takes "
        "1 T at unit partner. Remaining 39S proteins and structural tRNA "
        "are included in the finite complement. No subunit loss after capture."
    )
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    uptake = parameter(0.7 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    deliver = flow(source=precursor, target=available, rate=uptake * precursor)
    join = cycle(
        rate=association * available * complement,
        per_cycle=[spend(1, available), spend(1, complement), form(1, assembled)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "mrpl11_mrna", U)
engaged = cell.stock(cytosol, "mrpl11_ribosomes", U)
precursor = cell.stock(cytosol, "mrpl11_precursor", U)
free = cell.stock(matrix, "mrpl11_free", U)
scaffold = cell.stock(matrix, "large_subunits_lacking_mrpl11", U)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged,
                        product=precursor).named("translate_mrpl11")
entry = LargeSubunitEntry(precursor=precursor, available=free, complement=scaffold, assembled=immature)
parts: tuple[Component, ...] = (
    supply, entry,
    degradation(free, 0.1 / T, source="Borrow 10 T mean free lifetime from l06_mterf4."),
)
# Matched scaffold pulse. No MRPL11 translation until a persistent message is supplied.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, precursor: 0 * U, free: 0 * U, scaffold: 1 * U,
}
