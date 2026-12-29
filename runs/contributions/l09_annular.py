"""R-HSA-190829 and PMC3048889, mammalian CX43 association with
LC3 and p62. Select the autophagic fraction of internalized plaques.
One patch equivalent counts one channel including the adjacent
cell's hemichannel. Restrict to a compatible Cx43 partner pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l01_gjc2 import cx43
from runs.contributions.l03_sqstm1 import MitochondrialClustering, receptor
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gja1 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionRemoval(Component):
    source = (
        "Borrow glial contact pairing 1/(U T) for apposed Cx43 "
        "hexamers. Commit paired channels to uptake at 0.25/T as "
        "a replacement for contact departure in this cohort. Pool "
        "scission and coat return without net coat loss. Assume "
        "ubiquitin recognition competence on arrival. After delivery "
        "assume one T for bulk acidic proteolysis at 1 U effective "
        "hydrolases, including membrane disruption and p62 loss."
    )
    local: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    proteases: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(0.25 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=docking * local * neighbor,
                 per_cycle=[spend(1, local), spend(1, neighbor), form(1, plaque)])
    uptake = cycle(rate=entry * plaque, per_cycle=[move(1, plaque, internal)])
    digest = cycle(rate=activity * delivered * proteases,
                   per_cycle=[spend(1, delivered), form(12, peptides)], publish_extent=True)


plaque, internal, clustered, closed = (
    cell.stock(cytosol, "cx43_" + name, U)
    for name in ("homotypic_plaque", "annular", "annular_p62", "annular_closed")
)
delivered = cell.stock(lysosome, "annular_cx43", U)
peptides = cell.stock(lysosome, "gja1_peptide_equivalents", U)
proteases = cell.stock(lysosome, "active_bulk_proteases", U)
parts: tuple[Component, ...] = (
    JunctionRemoval(local=surface, neighbor=cx43, plaque=plaque, internal=internal,
                    delivered=delivered, proteases=proteases, peptides=peptides),
    Access(pool=cx43).named("neighbor_cx43_access"),
    MitochondrialClustering(patch=internal, receptor=receptor, cluster=clustered).named("annular_p62"),
    ph.Expansion(catalyst=ph.active, cargo=clustered, charged=ph.charged,
                 lipid=ph.lipid, closed=closed).named("annular_enclosure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=lys.ready, spent=lys.spent).named("annular_delivery"),
    synthesis(proteases, 0.1 * U / T, source="Assume steady replacement at unit activity."),
    degradation(proteases, 0.1 / T, source="Borrow 10 T lysosomal HEXB lifetime."),
)
start: dict[Stock, Quantity] = {
    plaque: 0 * U, internal: 0 * U, clustered: 0 * U, closed: 0 * U,
    delivered: 0 * U, peptides: 0 * U, proteases: 1 * U,
}
