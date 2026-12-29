"""Q86VR2. PMID 34338405 identifies induced FAM134C-dependent
ER fragmentation and procollagen I quality control in cell models.
Use an optional pulse of competent receptor patches only. Assume
an accessible minority of immature trimers partitions into them,
with luminal recognition unresolved. Compare FKBP10 maturation
and secreted collagen at fixed input. Each fragment through delivery
retains one trimer and one receptor patch, indexed on the ER face.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_phagophore as ph
from runs.contributions.l02_fkbp10 import immature
from runs.contributions.l09_rtn3 import Fragmentation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenPartition(Fragmentation):
    source = (
        "Assume 0.1/T sorting at unit competent patch, one tenth "
        "the RTN3L fragmentation scale to represent incomplete "
        "eligibility. Borrow the common lipidation, ESCRT closure "
        "and fusion costs for each patch. Stop before proteolysis."
    )


competent, fragment, rim, bound, closed, delivered = states = tuple(
    cell.stock(cytosol, "retreg3_" + name, U) for name in (
        "competent_patch", "procollagen_i", "rim", "escrt_rim", "closed", "delivered",
    )
)
parts: tuple[Component, ...] = (
    CollagenPartition(tubules=immature, clusters=competent, fragments=fragment,
                      recruitment=0.1 / (U * T)),
    ph.Expansion(catalyst=ph.active, cargo=fragment, charged=ph.charged,
                 lipid=ph.lipid, closed=rim).named("retreg3_expansion"),
    ph.Closure(rim=rim, free=ph.free, bound=bound, closed=closed,
               vps4=ph.enzyme, atp=ph.atp_c, adp=ph.adp_c, pi=ph.phosphate_c).named("retreg3_closure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=ph.lys.ready, spent=ph.lys.spent).named("retreg3_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
