"""R-HSA-2162229. PMID 15510212 supports human sialin
transport. Use the GUSB product regardless of parent glycan.
Compare gulonate formation and Neu5Ac salvage at fixed acid
with varying GUSB input. Each exported six-carbon acid removes
one luminal proton and adds one displaced equivalent available
for pumping. No new carrier or sugar supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_slc17a5 import carrier, acid, displaced
from runs.contributions.l08_arsk import sugar
from runs.contributions.l08_miox import acid as cyt


class GlucuronateExport(Component):
    source = (
        "Use Reactome 1:1 proton symport. Assume dilute substrates "
        "with rapid cytosolic trapping by AKR1A1, so backflux and "
        "carrier saturation are negligible. Borrow Neu5Ac outward "
        "scale 0.5/(U² T). Shared acid limits both routes."
    )
    transporter: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    exterior: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(rate=activity * transporter * luminal * proton,
                   per_cycle=[move(1, luminal, exterior), move(1, proton, released)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    GlucuronateExport(transporter=carrier, luminal=sugar, exterior=cyt, proton=acid, released=displaced),
)
start: dict[Stock, Quantity] = {}
