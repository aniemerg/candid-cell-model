"""Replace part of the starting surface NOTCH1 pulse by intact
internal receptor. Vary free COMMD9 during Commander assembly with
no preassembled mobile stock. Compare Jagged occupancy and LDLR
return. Include loaded in both Commander and NOTCH1 inventories.
Exclude the DTX4 route which has already lost the ectodomain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import surface
from runs.contributions.l08_commander import localized
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NotchRetrieval(Component):
    source = (
        "Q9P000 PMC4639872 CCC-dependent Notch recycling and "
        "COMMD9 association with Notch1. Select completed endosomal "
        "Commander containing one COMMD9 as in l11_commd6. Assume "
        "one cargo per complex until return, permissive carrier "
        "fusion, unit capture as for Commander and 1 T transit as "
        "for TFRC. Choose 0.25/T lysosomal commitment matching "
        "sorting at 0.25 U Commander. Stop before degradation."
    )
    internal: Stock = reads_amount(U)
    sorter: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    diversion = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * internal * sorter,
                 per_cycle=[move(1, internal, loaded), spend(1, sorter)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, surface), form(1, sorter)], publish_extent=True)
    miss = flow(source=internal, target=committed, rate=diversion * internal, publish_total=True)


internal, loaded, committed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "intact_endosomal_notch1", "commander_notch1", "lysosome_destined_intact_notch1",
))
parts: tuple[Component, ...] = (
    NotchRetrieval(internal=internal, sorter=localized, loaded=loaded, surface=surface, committed=committed),
    Access(pool=localized).named("endosomal_commander_access"),
    Access(pool=internal).named("intact_endosomal_notch_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
