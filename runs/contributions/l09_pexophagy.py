"""R-HSA-9664855. PMID 26344566 supports p62 recognition of tagged
PEX5. PMID 17580304 supports LC3 binding by p62. Follow one eligible
peroxisomal patch through delivery, without inferring destruction of
an entire organelle. The cluster, carrier and delivered state retain
one import site, one Ub-p-PEX5, two ATM and one p62 cluster each.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l03_sqstm1 import MitochondrialClustering, receptor
from runs.contributions.l09_pex5_k209 import tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeroxisomalRecognition(MitochondrialClustering):
    source = (
        "Assume reversible p62 recruitment as on mitochondrial cargo "
        "at 1/(U T) with 2 T residence. Transfer the same shared LC3B "
        "equivalent onto PE during closure and keep outer LC3-PE "
        "available for recycling after fusion."
    )


cluster, closed, delivered = (
    cell.stock(cytosol, "pexophagy_" + stage, U) for stage in ("p62_patch", "carrier", "delivered")
)
parts: tuple[Component, ...] = (
    PeroxisomalRecognition(patch=tagged, receptor=receptor, cluster=cluster),
    ph.Expansion(catalyst=ph.active, cargo=cluster, charged=ph.charged,
                 lipid=ph.lipid, closed=closed).named("pexophagy_closure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=lys.ready, spent=lys.spent).named("pexophagy_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cluster, closed, delivered)}
