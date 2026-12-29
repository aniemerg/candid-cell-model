"""P09669. PMC10398661 human complex IV assembly modules.
Resolve COX6C within the MT-CO2 module before recruitment to
S3 with or without TIMM13. Choose copper loading before COX6C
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
        "Assume rapid sorting after TOM transit. Use one COX6C "
        "per oxidase monomer with the unit assembly slope of "
        "l03_timm23_sort and negligible loss during assembly."
    )
    subunit: Stock = reads_amount(U)
    copper_loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * subunit * copper_loaded,
                 per_cycle=[move(1, copper_loaded, complete), spend(1, subunit)], publish_extent=True)


message, engaged, precursor, held = (
    cell.stock(cytosol, "cox6c_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_cox6c", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_cox6c"),
    TomTransit(pore=free, cargo=precursor, engaged=held, delivered=inserted).named("cox6c_passage"),
    Cox6cJoining(subunit=inserted, copper_loaded=cua_loaded, complete=competent),
)
# Compare S3 output at fixed copper. Each retained CuA before or
# after joining holds two copper equivalents. Keep basal IV separate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, held, inserted)}
