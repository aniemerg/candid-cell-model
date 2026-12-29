"""OmniPath Q9P0L2 to O43602. Schaar et al., Neuron 2004,
doi:10.1016/S0896-6273(03)00843-2, MARK pretreatment reduces DCX
microtubule binding in vitro. Borrow family activity for MARK1.
Trace one inhibitory Ser phosphorylation equivalent on mobile DCX,
without claiming a unique site or combining with CDK5's lattice mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dcx import free
from runs.contributions.l07_mark1 import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MobileDCX(Component):
    source = (
        "Assume dilute kinase substrates and match MARK1 tau transfer "
        "at 1/T per unit ATP and kinase. Test negligible rebinding "
        "during the pulse. l01_dcx allocates free protein between track "
        "capture, KLHL15 and phosphorylation. No new microtubules formed."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=transfer * kinase * substrate * atp,
                   per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)


marked = cell.stock(cytosol, "soluble_mark_phospho_dcx", U)
reaction = MobileDCX(kinase=kinase, substrate=free, marked=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (reaction,)
# Include marked in total DCX and count one additional phosphate per event.
start: dict[Stock, Quantity] = {marked: 0 * U}
