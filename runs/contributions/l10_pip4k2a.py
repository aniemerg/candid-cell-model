"""P48426 RHEA:55992. Endolysosomal PI5P to PI(4,5)P2.

doi:10.1126/sciadv.aeb8658 supports an active alpha contribution
to the late endosome and lysosome pool. Lump acyl species, assuming
the MTMR6 product is accessible. Alpha competes with beta and gamma
for PI5P. OCRL removes the 5-phosphate, leaving the newly installed
4-phosphate on PI4P for PIK3C2B. No plasma membrane pool mixing.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import five
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_pip4k2b import bis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalAlphaTransfer(Component):
    source = (
        "PMID 26774281, ATP Km 5 µM. At an assumed local 100 µM/U "
        "use 0.05 U for soluble ATP. The PI5P value of 50 µM "
        "(PMID 20583997) lacks a mapping to surface amount. Assume "
        "half occupancy at 1 U lipid and 1/T maximum per active unit."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * substrate / (1 * U + substrate) * atp / (0.05 * U + atp),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "endosomal_active_pip4k2a", U)
route = EndosomalAlphaTransfer(enzyme=active, substrate=five, product=bis, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional membrane cohort for isoform comparison."),
    degradation(active, 0.05 / T, source="Borrow beta isoform active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
