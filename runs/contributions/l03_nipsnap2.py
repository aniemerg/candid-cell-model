"""O75323, Abudu et al. PMID 30982665 (human cells). Depolarization
exposes NIPSNAP2 on mitochondria and supports receptor recruitment.
Only score the p62-associated subset of already eligible cargo. NIPSNAP1
redundancy and other receptors preclude assigning absolute clearance
to p62 binding alone. No p62 catalytic activation inferred.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_sqstm1 import MitochondrialClustering, receptor, ph, lys
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Surface patch equivalents on the cytosolic face, distinct from
# matrix NIPSNAP2 and mutually exclusive with the generic patch input.
surface, bound, closed, delivered = (
    cell.stock(cytosol, "nipsnap2_surface_" + state, U)
    for state in ("exposed", "p62_bound", "p62_closed", "p62_delivered")
)
# Carry over the generic model's one p62 cluster per cargo equivalent,
# 1/(U T) encounter and 0.5/T release as matched assumptions.
parts: tuple[Component, ...] = (
    MitochondrialClustering(patch=surface, receptor=receptor,
                            cluster=bound).named("nipsnap2_p62"),
    ph.Expansion(catalyst=ph.active, cargo=bound, charged=ph.charged,
                 lipid=ph.lipid, closed=closed).named("nipsnap2_closure"),
    ph.AutophagicDelivery(
        closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
        outer=ph.outer, available=lys.ready, spent=lys.spent,
    ).named("nipsnap2_delivery"),
)
# At fixed exposed cargo, generic patch and limited p62 compare zero
# association here with matched association. Recruitment competes for
# receptor before the shared LC3 and fusion gates. The four states sum
# to input cargo and the last three each retain one receptor equivalent.
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, bound, closed, delivered)}
