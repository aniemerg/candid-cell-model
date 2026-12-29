"""Close the optional CPLANE to IFT-A to dynein-2 transport loop.

In the l12_cplane pulse, enable one U of launch capacity and supply
l08_dynein2.motor. Compare empty vs occupied basal CPLANE. Distinguish
local unloading from retrograde return. available + localized + tip is
the conserved peripheral IFT-A amount. No launch slots are assumed in the
original basal-only scenario.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional,
    reads_amount, share,
)
from runs.contributions.l08_dynein2 import tip
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cplane import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnterogradeIFT(Component):
    source = (
        "R03 Q9H799 row 687807 (IMP, fibroblast cilium assembly). "
        "PMID 27158779 supports basal peripheral loading by CPLANE, "
        "already represented in l12_cplane. PMC6445692 Fig 4, mammalian "
        "IFT88 imaging supports kinesin-2-dependent train movement to tip. "
        "Assume peripheral IFT-A rides complete trains, with stable basal "
        "launch capacity and rapid kinesin reuse. Borrow l08_dynein2's "
        "one ATP budget unit per trip. At unit launch and ATP with 0.25 U "
        "KIF3, match basal unloading at 0.25/T. Allow twice the summed "
        "reference hazard before proportional sharing."
    )
    slots: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(basal, capacity=ceiling * basal, grant=proportional)
    turnover = parameter(1 / (U * U * U * T), nonnegative=True)
    depart = cycle(
        rate=turnover * motor * slots * basal * atp,
        per_cycle=[move(1, basal, distal), move(1, atp, adp)],
        publish_extent=True,
    )


slots = cell.stock(cytosol, "basal_ift_launch_capacity", U)
traffic = AnterogradeIFT(slots=slots, motor=motor, basal=localized, distal=tip, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (traffic,)
start: dict[Stock, Quantity] = {slots: 0 * U}
