"""R-HSA-9664880, PMIDs 19398892 and 23239026. Include the
cooperative NBR1-p62 cohort in mammalian pexophagy. No claim
that all NBR1 recruitment requires p62. l09_pexophagy retains
its p62-only branch. All use one LC3-PE unit per patch.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l03_sqstm1 import MitochondrialClustering
from runs.contributions.l09_pexophagy import cluster, tagged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CooperativeRecruitment(MitochondrialClustering):
    source = (
        "Assume one NBR1 recruitment equivalent per p62-coated patch "
        "and the same 1/(U T) association and 0.5/T escape scales. "
        "Allow escape only before closure. Include one p62 and NBR1 "
        "in each joint, closed and delivered state. No new Ub use."
    )


nbr1, joint, closed, delivered = (
    cell.stock(cytosol, "nbr1_" + state, U)
    for state in ("available", "p62_pex5_patch", "pexophagy_carrier", "pexophagy_delivered")
)
class DirectRecruitment(MitochondrialClustering):
    source = (
        "R-HSA-9664871. PMID 23239026 supports NBR1 recruitment "
        "and pexophagy without p62 at elevated NBR1 in mammalian cells. "
        "Use optional NBR1-competent input only. Hypothesize an exposed "
        "tagged PEX5 patch permits direct recruitment via membrane and "
        "ubiquitin contacts. Borrow cooperative rates pending affinity data. "
        "Keep NBR1 and the patch together during delivery, no p62 debit."
    )


direct, carrier, arrived = (
    cell.stock(cytosol, "nbr1_only_" + state, U)
    for state in ("pex5_patch", "pexophagy_carrier", "pexophagy_delivered")
)
parts: tuple[Component, ...] = (
    Access(pool=nbr1).named("nbr1_pexophagy_access"),
    DirectRecruitment(patch=tagged, receptor=nbr1, cluster=direct),
    ph.Expansion(catalyst=ph.active, cargo=direct, charged=ph.charged,
                 lipid=ph.lipid, closed=carrier).named("nbr1_direct_closure"),
    ph.AutophagicDelivery(closed=carrier, ready=ph.ready, cis=ph.cis, delivered=arrived,
                          outer=ph.outer, available=lys.ready, spent=lys.spent).named("nbr1_direct_delivery"),
    CooperativeRecruitment(patch=cluster, receptor=nbr1, cluster=joint),
    ph.Expansion(catalyst=ph.active, cargo=joint, charged=ph.charged,
                 lipid=ph.lipid, closed=closed).named("nbr1_pexophagy_closure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=lys.ready, spent=lys.spent).named("nbr1_pexophagy_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nbr1, joint, closed, delivered, direct, carrier, arrived)}
