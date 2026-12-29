"""OPM-P54646-O00763. PMC1890393 human skeletal muscle
alpha2:beta2:gamma3 activity correlates with phosphorylation
of ACC beta (Ser221 numbering, r² 0.65). Choose this trimer
and the existing human ACC2 inhibitory mark (PMID 19900410).
Assume PRKAA2 catalyzes direct transfer within that complex.
Correlation alone cannot establish exclusivity. Preserve the
alpha1 route and allocation in l10_prkaa1.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_gamma3 import GammaThreeBrake
from runs.contributions.l10_prkaa1 import acc2, disabled, atp_c, adp_c, amp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MuscleACC2Brake(GammaThreeBrake):
    source = (
        "Reuse gamma3 nucleotide protection (PMID 26542978), "
        "no direct AMP enhancement. Borrow the 0.4/(U² T) "
        "basal alpha1 ACC2 transfer coefficient and 0.5/T "
        "unprotected deactivation. Treat loss of kinase activity "
        "as sequestration of intact trimer during this pulse."
    )


active = cell.stock(cytosol, "active_ampk_a2b2g3", U)
inactive = cell.stock(cytosol, "deactivated_ampk_a2b2g3", U)
parts: tuple[Component, ...] = (
    MuscleACC2Brake(active=active, inactive=inactive, target=acc2, inhibited=disabled,
                    atp=atp_c, adp=adp_c, signal=amp),
    degradation(active, 0.1 / T, source="Borrow gamma3 lifetime without replacement."),
    degradation(inactive, 0.1 / T, source="Same lifetime during sequestration."),
)
# At equal ACC2 and alpha1 input vary the finite active trimer.
# Each ATP to ADP transfer leaves one disabled ACC2, delaying
# malonyl-CoA formation and preserving free CPT1. Count loaded
# carboxybiotin alongside free and marked sites for ACC2 balance.
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U}
