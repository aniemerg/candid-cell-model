"""Q9BPW8 and O75323, Abudu et al. PMID 30982665 (human cells). Depolarization
exposes NIPSNAP1 and NIPSNAP2 on mitochondria and supports receptor recruitment.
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

def recruitment(label):
    surface, bound, closed, delivered = (
        cell.stock(cytosol, label + "_surface_" + state, U)
        for state in ("exposed", "p62_bound", "p62_closed", "p62_delivered")
    )
    # One cluster per cargo equivalent. Use matched 1/(U T)
    # encounter and 0.5/T release in the absence of relative Kd.
    components = (
        MitochondrialClustering(patch=surface, receptor=receptor,
                               cluster=bound).named(label + "_p62"),
        ph.Expansion(catalyst=ph.active, cargo=bound, charged=ph.charged,
                     lipid=ph.lipid, closed=closed).named(label + "_closure"),
        ph.AutophagicDelivery(
            closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
            outer=ph.outer, available=lys.ready, spent=lys.spent,
        ).named(label + "_delivery"),
    )
    return components, (surface, bound, closed, delivered)


# Partition eligible patches by the dominant exposed adaptor.
# Never count the same patch twice. Compare all NIPSNAP1, all
# NIPSNAP2 and an even split at fixed total. With matched rates
# the combined receptor demand should remain unchanged. Each
# state after recruitment holds one receptor until delivery.
first, states1 = recruitment("nipsnap1")
second, states2 = recruitment("nipsnap2")
surface1, bound1, closed1, delivered1 = states1
surface, bound, closed, delivered = states2
parts: tuple[Component, ...] = first + second
# Total NIPSNAP1 half-lives (361.885 and 366.605 h in primary
# hepatocytes, PMID 29449567 Data 2 row 3029) do not constrain
# exposed lifetime. Follow only the short delivery pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states1 + states2}
