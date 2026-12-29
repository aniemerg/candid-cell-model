"""Reactome R-HSA-5205673 and R-HSA-5205649. Follow the p62-linked subpopulation only.
PMID 20890124 found Parkin-associated polyubiquitin and p62 recruitment
and a clustering requirement without obligatory p62 for mitophagy.
This cargo pulse does not quantify total organelle loss or assume p62
is sufficient for recognition in the absence of other adaptors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitochondrialClustering(Component):
    source = (
        "Take a finite pretagged cytosol-facing mitochondrial patch and "
        "one preassembled p62 cluster per normalized cargo equivalent. "
        "Assume 1 T encounter at unit cluster, matching closure. Bound "
        "p62 can dissociate before closure. Assume 2 T mean residence, "
        "twice the reference closure time. After closure p62 travels "
        "with cargo. No replenishment or turnover before fusion."
    )
    patch: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    # Match the 2/T sharing ceiling on free p62 in l12_aggresome.
    fates = share(cluster, capacity=limit * cluster, grant=proportional)
    detach = cycle(
        rate=release * cluster,
        per_cycle=[spend(1, cluster), form(1, patch), form(1, receptor)],
        publish_extent=True,
    )
    recruit = cycle(rate=association * receptor * patch,
                    per_cycle=[spend(1, receptor), spend(1, patch), form(1, cluster)],
                    publish_extent=True)


patch, receptor, cluster, closed, delivered = (
    cell.stock(cytosol, name, U) for name in (
        "polyubiquitinated_mito_patch", "available_sqstm1_clusters", "sqstm1_mito_patch",
        "closed_sqstm1_mito_carrier", "lysosome_delivered_sqstm1_mito_patch",
    )
)
binding = MitochondrialClustering(patch=patch, receptor=receptor, cluster=cluster)
# Lump LC3-PE engagement with closure, never bind soluble LC3 as
# membrane cargo. The separate outer-face marker recycles after fusion.
expansion = ph.Expansion(catalyst=ph.active, cargo=cluster, charged=ph.charged,
                         lipid=ph.lipid, closed=closed).named("sqstm1_mito_expansion")
fusion = ph.AutophagicDelivery(
    closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
    available=lys.ready, spent=lys.spent,
).named("sqstm1_mito_delivery")
parts: tuple[Component, ...] = (binding, expansion, fusion)
# At fixed tagged input and limited LC3 compare release with zero
# release. Free receptor can rebind mitochondrial cargo or engage
# l12_aggresome.released. Add cluster, closed and delivered in each
# branch to free receptor for the full p62 balance.
# At unit tagged patch and ER fragment inputs compare 0 vs 1 U cluster
# supply for competition with RTN3L. Cluster + closed + delivered each
# count once toward the initial patch and receptor totals.
start: dict[Stock, Quantity] = {
    patch: 0 * U, receptor: 0 * U, cluster: 0 * U, closed: 0 * U, delivered: 0 * U,
}
