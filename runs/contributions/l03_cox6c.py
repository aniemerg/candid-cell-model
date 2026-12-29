"""P09669, P10176. PMC10398661 human complex IV assembly modules.
Resolve COX6C and COX8A within the MT-CO2 module before recruitment to
S3 with or without TIMM13. Choose copper loading before their
association for accounting. The molecular order is uncertain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import cua_loaded, competent
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Cox6cJoining(Component):
    source = (
        "Assume rapid sorting after TOM transit. Use one COX6C and COX8A "
        "per oxidase monomer with the unit assembly slope of "
        "l03_timm23_sort and negligible loss during assembly."
    )
    subunit: Stock = reads_amount(U)
    eighth: Stock = reads_amount(U)
    copper_loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=association * subunit * eighth * copper_loaded,
                 per_cycle=[move(1, copper_loaded, complete), spend(1, subunit), spend(1, eighth)],
                 publish_extent=True)


message, engaged, precursor, held = (
    cell.stock(cytosol, "cox6c_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_cox6c", U)
# Both subunits compete for the same TOM entry capacity.
message8, engaged8, precursor8, held8 = (
    cell.stock(cytosol, "cox8a_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted8 = cell.stock(matrix, "inserted_cox8a", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_cox6c"),
    TomTransit(pore=free, cargo=precursor, engaged=held, delivered=inserted).named("cox6c_passage"),
    tr.Translation(message=message8, free=tr.free, engaged=engaged8, product=precursor8).named("translate_cox8a"),
    TomTransit(pore=free, cargo=precursor8, engaged=held8, delivered=inserted8).named("cox8a_passage"),
    Cox6cJoining(subunit=inserted, eighth=inserted8, copper_loaded=cua_loaded, complete=competent),
)
# Compare S3 output at fixed copper. Each retained CuA before or
# after joining holds two copper equivalents. Keep basal IV separate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, held, inserted)}
start.update({s: 0 * U for s in (message8, engaged8, precursor8, held8, inserted8)})
