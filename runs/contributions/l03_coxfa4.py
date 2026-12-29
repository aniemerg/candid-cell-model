"""O00483, PMID 22902835. COXFA4 (NDUFA4) joins complex IV.
Human cryo-EM doi:10.1038/s41467-025-68274-3 motivates exchange
with HIGD2A. Extrapolate the late respirasome intermediate to the
explicit oxidase assembly cohort. Use the PET100-dependent endpoint
as a pooled completion step without assigning direct interaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import late_iv, higd2a, precursor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class TerminalSubunitExchange(Component):
    source = (
        "Assume a single effective exchange with one incoming "
        "subunit per oxidase and no rebinding after completion. "
        "Use the CO3 joining slope and rapid post-TOM sorting."
    )
    incoming: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    replace = cycle(rate=joining * incoming * intermediate,
                    per_cycle=[move(1, intermediate, complete), spend(1, incoming), form(1, released)],
                    publish_extent=True)


message, engaged, cargo, outer = (
    cell.stock(cytosol, "coxfa4_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_coxfa4", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_coxfa4"),
    TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=inserted).named("coxfa4_passage"),
    TerminalSubunitExchange(incoming=inserted, intermediate=late_iv, released=higd2a, complete=precursor),
)
# At fixed CO3 compare orphan loss as message varies. One HIGD2A
# stays with each protected, ready and late intermediate until exchange.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, cargo, outer, inserted)}
