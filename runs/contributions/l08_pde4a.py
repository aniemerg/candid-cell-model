"""P27815 RHEA:25277. Purified human PDE4A catalytic domain expressed
in Sf9 cells (PMID 11566027) gave Km 2 µM for cAMP. Borrow l01_pde4c
bulk mapping of 1 µM per U, giving 2 U. The separate catalytic-domain
comparison (PMID 17727341, Table 2) gives an alternative 5.1 U under
that mapping. Neither assay determines intact cellular turnover.

The same cAMP supports PKA activation, transfer to neighboring cells
and ciliary exchange. One AMP returns to the cytosolic adenylate pool
per hydrolyzed cAMP. Count accessible active sites, not whole oligomers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def hydrolysis_type(affinity: Quantity):
    class BulkPde4a(Component):
        source = (
            "Use the 2 µM assay as reference. Borrow PDE4C illustrative "
            "1/T saturated site turnover, with water, metals and proton "
            "buffering implicit. Assume a uniformly accessible cytosolic pool."
        )
        enzyme: Stock = reads_amount(U)
        substrate: Stock = reads_amount(U)
        product: Stock = reads_amount(U)
        turnover = parameter(1 / T, nonnegative=True)
        km = parameter(affinity, within=(0.001, 1000))
        hydrolyze = cycle(rate=turnover * enzyme * substrate / (km + substrate),
                          per_cycle=[move(1, substrate, product)], publish_extent=True)

    return BulkPde4a


BulkPde4a = hydrolysis_type(2 * U)


active = cell.stock(cytosol, "active_pde4a_sites", U)
route = BulkPde4a(enzyme=active, substrate=camp, product=amp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.005 * U / T, source="Assume 0.1 U steady sites, matching cyclase abundance."),
    degradation(active, 0.05 / T, source="Borrow PDE4C synthetic 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U}
