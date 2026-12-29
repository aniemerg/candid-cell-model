"""GNPAT abundance, not substrate supply, is what limits active AGPS.

R-HSA-390427 (1-palmitoylglycerone phosphate + hexadecanol =>
O-hexadecylglycerone phosphate + palmitate) is already implemented: the
acyl-for-alkyl exchange is l11_agps.EtherBranch, its ester substrate
comes from GNPAT (l05_gnpat), its hexadecanol from FAR1 (l10_far1, which
already carries plasmalogen feedback on the alcohol), and PTS2 import
and TYSND1 maturation are in l08_pts2 and l06_tysnd1_agps. The exchange
is not reimplemented here.

The limiting partner the event's own catalyst list points at is the
other catalyst group, GNPAT O15228. AGPS and GNPAT sit on the two faces
of the same peroxisomal membrane and the human deficiencies are not
independent: in rhizomelic chondrodysplasia punctata type 2, where GNPAT
is lost, AGPS protein is also reduced, while AGPS loss (type 3) leaves
GNPAT activity present. PMID 10215861 and PMID 10415121, both cited by
the event, characterise the two activities and the patient complementation
groups behind that asymmetry. The direction is measured; the asymmetry
is why this module makes AGPS depend on GNPAT and not the reverse.

What this changes. l11_agps retired active AGPS at a flat 0.05/T,
borrowed from the ACAA1 20 T active lifetime, with no partner dependence;
that fixed coefficient absorbed exactly this stabilisation. Retirement of
active AGPS now has one owner, this module, and l11_agps's degradation
line is removed in the same commit so the stock carries one loss. The
borrowed 0.05/T becomes the protected limit reached at excess GNPAT, and
an equal second term is added that only applies when GNPAT is absent, so
AGPS turns over twice as fast in a GNPAT-free peroxisome. Measured: that
AGPS falls without GNPAT. Assumed and replaceable: the twofold size of
the effect, and half-maximal protection at 1 U matrix-face GNPAT. The
hepatocyte half-lives in the record (AGPS 70.346 and 67.626 h, GNPAT
51.022 and 48.605 h; PMID 29449567 Data 2 rows 138 and 1840) are
measured but have no mapping to T, so they are not converted here; they
do show the two proteins are of a similar order, which is the only use
made of them. AGPS copies/cell (5.2e5, PMID 35579278 EV2 Tab3 row 1972)
likewise fixes no active matrix U, as l11_agps already notes.

What another component sees. Less active AGPS slows the ether exchange,
so hexadecyl-DHAP formation falls, palmitate release into the shared C16
acid pool of l06_c24_to_c14 falls with it, and hexadecanol accumulates
instead of being spent, which FAR1's own feedback then sees. The ester
left unconsumed is still carried to the outer face for DHRS7B reduction
by l11_agps, so the ester and ether branches shift against each other
rather than the material being lost.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount,
)
from runs.contributions import l05_gnpat as gnpat
from runs.contributions import l11_agps as agps


class PartnerProtectedLoss(Component):
    source = (
        "PMID 10215861 and PMID 10415121 with the RCDP complementation "
        "groups: AGPS protein falls when GNPAT is absent, while GNPAT "
        "survives AGPS loss. Assumed saturable protection, half-maximal "
        "at 1 U matrix-face GNPAT, with the protected coefficient equal "
        "to the 0.05/T ACAA1 lifetime l11_agps borrowed and an equal "
        "unprotected excess, so loss runs between 0.05/T and 0.10/T. No "
        "degradation route, ligase or protease is identified, so this "
        "stays a first-order loss and not a reaction; fragment recycling "
        "is outside the boundary, as in runs.protein_turnover. The "
        "denominator carries the 1 U scale and cannot empty."
    )
    protein: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    protected = parameter(0.05 / T, nonnegative=True)
    unprotected_excess = parameter(0.05 / T, nonnegative=True)
    half_protection = parameter(1 * U, nonnegative=True)
    degrade = flow(
        source=protein,
        target=external("protein_fragments"),
        rate=(protected + unprotected_excess * half_protection / (half_protection + partner))
        * protein,
        publish_total=True,
    )


parts: tuple[Component, ...] = (
    PartnerProtectedLoss(protein=agps.active, partner=gnpat.active).named(
        "l06b_agps_gnpat_protected_loss"),
)
# No stock is declared here. Active AGPS stays with l11_agps for its
# declaration, starting amount and supply through PTS2 import and TYSND1
# maturation; matrix-face GNPAT stays with l05_gnpat, which also keeps its
# own supply and loss. Retirement is this pool's only demand, so no
# allocation policy is needed or added. Compare ether exchange extent,
# palmitate release and hexadecanol accumulation at matched AGPS import
# with GNPAT supplied and withheld.
start: dict[Stock, Quantity] = {}
