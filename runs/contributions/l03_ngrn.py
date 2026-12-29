"""R-HSA-9936243. PMID 27667664 Fig 6 links NGRN and the
mitochondrial RNA granule module to 16S abundance. RPUSD4 remains
the sole U1397 isomerase here. Test NGRN-dependent precursor
stability as a hypothesis for this abundance effect without assigning
a catalytic site, direct RNA contact or fixed module stoichiometry.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l03_fastkd2 import MatrixUridineIsomerization, parts as processing
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrecursorStability(Component):
    source = (
        "Q9NPE2. Assume rapid protective occupancy with unit midpoint. "
        "Preserve 0.2/T retirement at 1 U NGRN and choose twice this "
        "loss in its absence. Restrict protection to unmarked 16S."
    )
    factor: Stock = reads_amount(U)
    retirement: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    protect = control(target=retirement,
                      replace=retirement.baseline * (midpoint + 1 * U) / (midpoint + factor))


active = cell.stock(matrix, "granule_available_ngrn", U)
route = PrecursorStability(factor=active, retirement=next(
    part for part in processing if isinstance(part, MatrixUridineIsomerization)).retire)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0.05 * U / T, source="Maintain unit granule-competent pool."),
    degradation(active, 0.05 / T, source="Borrow RPUSD4 mean lifetime."),
)
# At equal FASTKD2 output vary NGRN. Compare TRMT61B input while
# counting unmarked 16S, cumulative retirement and RPUSD4 transfers.
start: dict[Stock, Quantity] = {active: 1 * U}
