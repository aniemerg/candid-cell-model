"""Q9HC36 RHEA:47756. Human matrix 16S G1370 is genomic G3040.

PMID 35177605 supports MRM3 before MRM2-dependent U1369 marking.
Assume the original l06_mterf4 immature pool is already competent at
G1370. Resolve an extra upstream cohort before MTERF4 encounter.
No claim about a universal order of MTERF4 binding. Only the G1370
transfer resolved here charges explicit SAM. The existing MRM2 step
retains its implicit donor and structural exit without a U1369 mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l06_mterf4 import immature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LargeSubunitG1370(Component):
    source = (
        "Assume one protected MRM3 per engaged particle. Match the "
        "MTERF4 1 T encounter time at unit abundance. Assume 1 U SAM "
        "half saturation and 1/T maximal exit. Bound particles hold "
        "enzyme during donor limitation. Free exits limited to 2/T."
    )
    enzyme: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    bind = cycle(rate=capture * enzyme * rna,
                 per_cycle=[spend(1, enzyme), spend(1, rna), form(1, bound)])
    methylate = cycle(
        rate=turnover * bound * donor / (1 * U + donor),
        per_cycle=[spend(1, bound), spend(1, donor), form(1, enzyme), form(1, spent), form(1, ready)],
        publish_extent=True,
    )


active = cell.stock(matrix, "free_mrm3", U)
rna = cell.stock(matrix, "lsu_before_gm1370", U)
bound = cell.stock(matrix, "mrm3_bound_lsu", U)
route = LargeSubunitG1370(enzyme=active, rna=rna, bound=bound, donor=sam, spent=sah, ready=immature)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume delivery balances 1 U free MRM3."),
    degradation(active, 0.1 / T, source="Borrow MRM2 mean lifetime of 10 T."),
)
# RNA plus bound plus methylation extent counts the full input.
start: dict[Stock, Quantity] = {active: 1 * U, rna: 0 * U, bound: 0 * U}
