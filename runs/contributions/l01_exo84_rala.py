"""PMID 14525976. Mammalian Ral regulates assembly through
Exo84 and Sec5. Resolve recruitment of the EXOC8-bearing half
by GTP-RalA and encounter with the Sec5 half, with sequential
effector exchange. Compare
MYO1C delivery and octamer supply with variable RalGPS1.

Each intermediate holds one GTP-RalA and one EXOC5/6B/7/8
tetramer. Each completion consumes one of each tetramer and
returns GTP-RalA. Hydrolysis remains on the free switch route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_exoc3 import SecSixContact, first, second, free
from runs.contributions.l08_ralgps1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Exo84Encounter(SecSixContact):
    source = (
        "Assume one accessible Exo84 on the second tetramer and "
        "borrow 1/(U T) capture and 0.5/T escape from Sec6 pairing."
    )


class LocalExocystClosure(Component):
    source = (
        "Assume local presentation doubles the 1/(U T) basal "
        "assembly coefficient. Pool transient Sec5 contact and "
        "release of the switch into the irreversible closure step."
    )
    presented: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    octamer: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    joining = parameter(2 / (U * T), nonnegative=True)
    complete = cycle(rate=joining * presented * target,
                     per_cycle=[move(1, presented, octamer), spend(1, target), form(1, switch)],
                     publish_extent=True)


held = cell.stock(cytosol, "rala_gtp_exoc5_6b_7_8", U)
parts: tuple[Component, ...] = (
    Exo84Encounter(first=active, second=second, pair=held),
    Access(pool=first).named("sec5_half_access"),
    Access(pool=second).named("exo84_half_access"),
    Access(pool=held).named("rala_exo84_access"),
    LocalExocystClosure(presented=held, target=first, octamer=free, switch=active),
)
start: dict[Stock, Quantity] = {held: 0 * U}
