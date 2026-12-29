"""P07919, R-HSA-9866132. Count one IMS-facing hinge per
complex III protomer. PMID 34750991 finds impaired activity
and smaller complexes in human cells lacking intact UQCRH.
Trace only the full-capacity assembly branch. A set lacking
the hinge is not assigned a measured residual activity.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_cyc1 import rest
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class HingeSupply(FinalSubunit):
    source = (
        "Assume prompt import and folding on the IMS side after "
        "cytosolic translation as for UQCR11. Count a set before "
        "allocating it to holo-CYC1. Bookkeeping order only. "
        "Borrow CIII joining rate 0.5/(U T). Stable subunit "
        "cohort over the short assembly pulse."
    )


message = cell.stock(cytosol, "uqcrh_mrna", U)
engaged = cell.stock(cytosol, "uqcrh_ribosomes", U)
hinge = cell.stock(matrix, "ims_uqcrh", U)
complement = cell.stock(matrix, "ciii_sets_without_cyc1_uqcrh", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=hinge).named("translate_uqcrh"),
    HingeSupply(precursor=complement, subunit=hinge, product=rest),
)
# Replace preformed completion sets with complement plus holo-CYC1.
# At equal CYTB input vary message and follow quinol oxidation.
# One newly allocated set accounts for one translated hinge.
# Niu PMID 35579278 row 3247 median 881000 copies per human
# hepatocyte does not specify free IMS availability.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, hinge: 0 * U, complement: 0 * U}
