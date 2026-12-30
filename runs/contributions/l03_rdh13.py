"""Q8NBN7 RHEA:25033. Human RDH13, PMID 18039331 Table 1.

Select the reductive interval. Purified enzyme apparent retinal Km
3.2 micromolar and Vmax 230 nmol/min/mg vs approximate retinol
oxidation Vmax 5 nmol/min/mg. Assume rapid retinoid partition and
outer-membrane cofactor exchange on the intermembrane-space side of
the inner membrane. Use the accessible cytosolic pools, excluding
matrix NADPH. The returned alcohol can bind RBP1 or enter AWAT2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InnerMembraneReduction(Component):
    source = (
        "Assume 10 micromolar/U for accessible retinal and NADPH "
        "(cofactor convention from RDH14), hence 0.32 U and 0.15 U "
        "from 3.2 and 1.5 micromolar. Assume independent saturation "
        "and 1/T maximal turnover on the RDH14 scale because mg/U is "
        "unknown. Buffer protons. Share retinal at two pool equivalents/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # substrate shares the allocation published by l08_hsd17b13.
    reduce = cycle(
        rate=turnover * enzyme * substrate / (0.32 * U + substrate) * donor / (0.15 * U + donor),
        per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(matrix, "ims_facing_rdh13", U)
route = InnerMembraneReduction(enzyme=active, substrate=retinal, product=retinol, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced import and membrane association."),
    degradation(active, 0.1 / T, source="Borrow RDH14 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_rdh13_active_access"),
)
