"""Q96LJ7 rows 620154-55 support ER association.

PMID 30031147, purified recombinant human DHRS1 is an NADPH reductase
and likely monotopic ER protein. Use UniProt Q96LJ7 isatin reduction
because its product is defined. This optional assay substrate is not an
estimate of endogenous load. Catalytic access to cytosolic NADPH is a
topology assumption. Preserve the distinct luminal HSD11B1 redox pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarbonylReduction(Component):
    source = (
        "Assume a short product-poor pulse with buffered protons. "
        "Use a 1 T low-load reduction time at unit enzyme and donor, "
        "comparable to the modeled AKR1B1 demand. No rate fitted."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_cytosolic_face_dhrs1", U)
isatin = cell.stock(cytosol, "isatin", U)
product = cell.stock(cytosol, "hydroxyindolinone_3", U)
reaction = CarbonylReduction(enzyme=enzyme, substrate=isatin, product=product, donor=nadph, spent=nadp)
supply = synthesis(enzyme, 0.1 * U / T, source="Illustrative ER insertion balancing 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime as for AKR1B1.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Supply isatin explicitly. Product counts NADPH spent in competition
# with thioredoxin reduction. The free NADP(H) sum is unchanged by this step.
start: dict[Stock, Quantity] = {enzyme: 1 * U, isatin: 0 * U, product: 0 * U}
