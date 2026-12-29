"""An optional ER-tubule pulse alongside the shared cytosolic cargo.

O95197 GO:0061709 (IMP 84414). PMID 28617241 mammalian-cell experiments
implicate the long RTN3 isoform, its oligomerization and LC3 association.
Restrict this route to tubular ER. Keep the receptor with the fragment.
Separate delivery counters prevent assigning a default cargo composition
to ER membranes. Index patches from the cytosolic face.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fragmentation(Component):
    source = (
        "PMID 28617241. Count one competent RTN3L cluster per ER patch "
        "by normalization, leaving oligomer size unresolved. Assume a 1 T "
        "mean fragmentation time at 1 U clusters, comparable to closure."
    )
    tubules: Stock = reads_amount(U)
    clusters: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    fragment = cycle(
        rate=recruitment * tubules * clusters,
        per_cycle=[spend(1, tubules), spend(1, clusters), form(1, fragments)],
        publish_extent=True,
    )


tubules = cell.stock(cytosol, "er_tubule_patches", U)
clusters = cell.stock(cytosol, "rtn3l_clusters", U)
fragments = cell.stock(cytosol, "rtn3l_fragments", U)
closed = cell.stock(cytosol, "closed_er_autophagosomes", U)
delivered = cell.stock(cytosol, "lysosome_delivered_er_patches", U)
fragmentation = Fragmentation(tubules=tubules, clusters=clusters, fragments=fragments)
# Assume cluster-bound fragments recruit a lipidating patch as efficiently
# as the generic cargo. Borrow downstream closure and fusion rates directly.
expansion = ph.Expansion(catalyst=ph.active, cargo=fragments, charged=ph.charged,
                         lipid=ph.lipid, closed=closed).named("rtn3_expansion")
fusion = ph.AutophagicDelivery(
    closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
    available=lys.ready, spent=lys.spent,
).named("rtn3_delivery")
parts: tuple[Component, ...] = (
    fragmentation, expansion, fusion,
    Access(pool=ph.charged).named("charged_lc3_access"),
    Access(pool=ph.lipid).named("phagophore_lipid_access"),
    Access(pool=ph.ready).named("autophagosome_snare_access"),
    # ER tubule patches are also taken by the CCPG1 route in l05_ccpg1. One policy, owned here.
    Access(pool=tubules).named("l09_er_tubule_patch_access"),
)
# Add tubules to compete with a fixed generic pulse. Compare both fusion
# extents. Lysosome capacity remains in ready, spent and reforming states.
start: dict[Stock, Quantity] = {
    tubules: 0 * U, clusters: 1 * U, fragments: 0 * U, closed: 0 * U, delivered: 0 * U,
}
