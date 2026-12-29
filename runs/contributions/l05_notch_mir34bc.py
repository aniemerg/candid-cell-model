"""R-HSA-1606682. Mouse Notch1 and 3' UTR reporter assays in
HeLa cells (PMC3373245) motivate a conditional human comparison
for miR-34b and miR-34c. Exclude these guides from l04_mir34,
which represents the a cohort. Borrow the same single-message
exclusion assumption across NOTCH1 routes, keeping the two
reported sites unresolved. Count AGO2, guide and TNRC6C once
per held message. Only available MYC or NOTCH1 templates load.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_mir34bc as myc, l05_notch_mir200c as notch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FamilyCapture(notch.NotchCapture):
    source = (
        "R-HSA-1606682. Borrow miR-200c unit-input 1/T binding and "
        "release and 0.25/T inactivation. No guide ranking assumed."
    )


held = tuple(cell.stock(cytosol, "notch1_ago2_tnrc6c_mir34" + suffix, U) for suffix in "bc")
parts: tuple[Component, ...] = tuple(
    FamilyCapture(loaded=risc, effector=notch.effector, bound=occupied,
                  message=notch.message, inactive=notch.inactive).named("notch1_mir34" + suffix)
    for suffix, risc, occupied in zip("bc", myc.loaded, held)
)
start: dict[Stock, Quantity] = {s: 0 * U for s in held}
