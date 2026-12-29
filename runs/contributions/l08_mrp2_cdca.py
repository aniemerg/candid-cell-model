"""Refine MAR01853 to hepatic ABCC2 export after SULT2A1.
doi:10.1152/physrev.00027.2002 discusses canalicular MRP2 and
divalent bile salts. Apply that class assignment to the existing
CDCA monosulfate pool. Do not infer free CDCA transport by MRP2.
Use only the radixin-retained pump with its existing supply and loss.

At fixed starting CDCA compare sulfate retention and biliary
appearance as apical radixin changes. Count C24 once in free,
bound, conjugated and exported forms. Each exported molecule retains
one sulfate and costs one ATP per GEM. Water and H+ buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_cdca import sulfate
from runs.contributions.l12_rdx_abcc2 import active, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SulfatedBileExport(Component):
    source = (
        "Transfer the T4 glucuronide coefficient 1/(U² T) from "
        "l12_rdx_abcc2 in the low combined occupancy limit. "
        "No measured CDCA sulfate specificity assumed."
    )
    retained: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    export = cycle(rate=activity * retained * conjugate * atp,
                   per_cycle=[move(1, conjugate, bile), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


bile = cell.stock(cytosol, "bile_sulfochenodeoxycholate", U)
parts: tuple[Component, ...] = (
    SulfatedBileExport(retained=active, conjugate=sulfate, bile=bile,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {bile: 0 * U}
