"""Q86VR2 and Q8NC44. PMID 34338405 identifies induced FAM134A/C-dependent
ER fragmentation and procollagen I quality control in cell models.
Use an optional pulse of competent receptor patches only. Assume
an accessible minority of immature trimers partitions into them,
with luminal recognition unresolved. Compare FKBP10 maturation
and secreted collagen at fixed input. Each fragment through delivery
retains one trimer and one receptor patch, indexed on the ER face.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_phagophore as ph
from runs.contributions.l02_fkbp10 import immature
from runs.contributions.l09_rtn3 import Fragmentation
from runs.contributions.l09_annular import proteases, lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenPartition(Fragmentation):
    source = (
        "Assume 0.1/T sorting at unit competent patch, one tenth "
        "the RTN3L fragmentation scale to represent incomplete "
        "eligibility. Borrow the common lipidation, ESCRT closure "
        "and fusion costs for each patch. Track through lysosomal cleavage."
    )


class PatchDigestion(Component):
    source = (
        "PMC8447607 fibroblast procollagen quality control. Pool "
        "internal membrane opening with lysosomal bulk digestion at "
        "1/T per unit enzyme. Count a fragment set per trimer and "
        "its receptor patch, without inferring free amino acid yields."
    )
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    digest = cycle(rate=turnover * enzyme * cargo,
                   per_cycle=[move(1, cargo, products)], publish_extent=True)


# Treat induction as a boundary condition. FAM134A competes for
# the same immature fraction. Use equal sorting rates as a null
# estimate and pool the two routes only after receptor capture.
fam134a = cell.stock(cytosol, "retreg2_competent_patch", U)
products = cell.stock(lysosome, "fam134_procollagen_i_fragment_sets", U)
competent, fragment, rim, bound, closed, delivered = states = tuple(
    cell.stock(cytosol, "retreg3_" + name, U) for name in (
        "competent_patch", "procollagen_i", "rim", "escrt_rim", "closed", "delivered",
    )
)
parts: tuple[Component, ...] = (
    CollagenPartition(tubules=immature, clusters=competent, fragments=fragment,
                      recruitment=0.1 / (U * T)),
    CollagenPartition(tubules=immature, clusters=fam134a, fragments=fragment,
                      recruitment=0.1 / (U * T)).named("retreg2_capture"),
    Access(pool=immature).named("fam134_collagen_access"),
    PatchDigestion(enzyme=proteases, cargo=delivered, products=products),
    ph.Expansion(catalyst=ph.active, cargo=fragment, charged=ph.charged,
                 lipid=ph.lipid, closed=rim).named("retreg3_expansion"),
    ph.Closure(rim=rim, free=ph.free, bound=bound, closed=closed,
               vps4=ph.enzyme, atp=ph.atp_c, adp=ph.adp_c, pi=ph.phosphate_c).named("retreg3_closure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=ph.lys.ready, spent=ph.lys.spent).named("retreg3_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, fam134a, products)}
