"""RE-8878815. The [4Fe-4S] cluster forms on ISCA1:ISCA2 before transfer.

Reactome R-HSA-8878815, in iron-sulfur cluster biogenesis: a [4Fe-4S]
cluster forms on ISCA1:ISCA2 from two [2Fe-2S] equivalents. l01_niaufx
pools that fusion with reduction and delivery into one
carrier-dependent step and says so, so the scaffold never held a
cluster of its own: the late machinery there is always empty and its
clients draw small clusters only at the moment of transfer.

Here the machinery of l01_niaufx, which l03_nfs1_acp now builds from
free NDUFAB1 and l01_niaufx from ISCA1, ISCA2 and IBA57, reversibly
takes two transferable [2Fe-2S] of l01_niaufx and holds them as the
fused cluster. Another component sees those two equivalents withheld
while the scaffold is loaded, so METTL17 maturation in l01_niaufx,
NDUFV2 in l03_ndufv2, NDUFS7 and NDUFS8 in l03_ndufs8, ETFDH in
l03_etfdh, NDUFV1 in l03_ndufv1_load, MOCS1 and the CISD1 sites of
l01_cisd1 all compete with the loaded state for the same pool, and a
scaffold that is short of small clusters cannot hold one.

Limits. This resolves the loaded state and its draw on the pool; it
does not re-route the transfers. Those still read the unloaded
machinery in l01_niaufx and its subclasses, because that class is
shared by four modules and changing its ports would reach all of
them, so the cell now holds the scaffold-bound cluster alongside the
collapsed one-step route rather than in series with it. A later change
can put them in series by giving LateCluster the loaded form. Both
rates are assumed: the event gives none.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import machinery, small
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ScaffoldFusion(Component):
    source = (
        "R-HSA-8878815 for the two [2Fe-2S] equivalents and the "
        "scaffold. Assume 0.25/(U^2 T) fusion, the quadratic pair "
        "availability of the LateCluster law in l01_niaufx, and a 2 T "
        "mean stay before the pair comes apart again, so at the 2 U "
        "resting small-cluster pool about half the scaffold is loaded. "
        "Reductant and iron are already accounted for upstream."
    )
    scaffold: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    fusion = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    fuse = cycle(rate=fusion * scaffold * small * small,
                 per_cycle=[move(1, scaffold, loaded), spend(2, small)], publish_extent=True)
    part = cycle(rate=release * loaded,
                 per_cycle=[move(1, loaded, scaffold), form(2, small)], publish_extent=True)


loaded = cell.stock(matrix, "isca1_isca2_4fe4s", U)
parts: tuple[Component, ...] = (
    ScaffoldFusion(scaffold=machinery, small=small, loaded=loaded).named("l03_isca_scaffold_fusion"),
    Access(pool=loaded).named("l03_isca_loaded_scaffold_access"),
)
# The late machinery keeps its supply, loss and policy in l01_niaufx and
# the small cluster pool its own there. Illustrative: hold iron and
# cysteine fixed and compare METTL17 maturation with and without the
# loaded scaffold.
start: dict[Stock, Quantity] = {loaded: 0 * U}
