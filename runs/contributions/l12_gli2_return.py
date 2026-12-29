"""R-HSA-5610766. Test intact GLI2:SUFU retrieval in the Hedgehog
off state after l01_gli2_ift export. Use a GLI-loaded alternative
departure of the same IFT-A, IFT74/81 and dynein-2 train. The shared
track allocator limits both departures. Deliver intact trains into
the existing basal disassembly route. Do not move the same train
or charge its trip twice.

With equal IFT-B launch and low SMO vary returning train supply.
Compare receptor cargo access and SUFU recycling to GLI1. Each
return moves one intact GLI2:SUFU and one train, keeping both
protein balances closed. No inference about proteolytic processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gli2_ift import distal, basal, atp_c, adp_c, phosphate_c
from runs.contributions.l08_ift_return import train, basal as arrived
from runs.contributions.l09_turnover import Access


class GliReturn(Component):
    source = (
        "Assume rapid loading and one pair per participating train. "
        "Borrow l08_ift_return 1 T trip at unit ATP with one ATP "
        "equivalent. Use 1 U cargo midpoint and immediate unloading."
    )
    tip: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    passage = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    inward = cycle(rate=passage * carrier * atp * tip / (midpoint + tip),
                   per_cycle=[move(1, tip, base), move(1, carrier, delivered),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=distal).named("distal_sufu_gli2_access"),
    GliReturn(tip=distal, base=basal, carrier=train, delivered=arrived,
              atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
