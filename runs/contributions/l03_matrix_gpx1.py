"""Human-GEM MAR04121. Choose GPX1 P07203 for the matrix
GSH reaction. PRDX3 continues to use thioredoxin in l02_txnrd2.
Count active Sec sites in the mitochondrial cohort separately
from the completed cytosolic GPX1 sites in l05_eefsec.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_glrx2 import reduced, oxidized
from runs.contributions.l02_txnrd2 import peroxide
from runs.contributions.l05_eefsec import GlutathionePeroxidase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPeroxidase(GlutathionePeroxidase):
    source = (
        "Borrow cytosolic GPX1 1/(U² T) dilute response and "
        "two GSH per peroxide. Assume rapid internal regeneration "
        "of Sec and buffer the two waters released."
    )


active = cell.stock(matrix, "active_gpx1_sites", U)
parts: tuple[Component, ...] = (
    MatrixPeroxidase(enzyme=active, peroxide=peroxide, reduced=reduced, oxidized=oxidized),
    Access(pool=peroxide).named("matrix_peroxide_access"),
    synthesis(active, 0.025 * U / T, source="Assume balanced delivery at 0.25 U like matrix GSR."),
    degradation(active, 0.1 / T, source="Borrow GSR 10 T mean lifetime."),
)
# Compare PRDX3 disulfide formation at fixed SOD2 input. Each
# completed GPX1 and GSR round consumes one peroxide and one
# reducing equivalent while conserving GSH + twice GSSG.
start: dict[Stock, Quantity] = {active: 0.25 * U}
