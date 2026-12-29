"""Reactome 99 R-HSA-5624131 and R-HSA-5624132, PMID 22085962.
Separate cytosolic capture from boundary transit so ARL3 depletion
can leave carrier-bound NPHP3 on either side. Model passive exchange
of loaded carrier as a hypothesis. Local cargo displacement creates
a ciliary sink. No dedicated import motor assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_unc119b import cargo, carrier, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LoadedTransit(Component):
    source = (
        "Split the former 1 T entry into two 0.5 T mean waits at unit "
        "carrier before any recrossings. Assume equal effective volumes "
        "and symmetric rates for the bound tracer. Share ciliary cargo "
        "at 4/T between ARL3 release and outward passage."
    )
    cargo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(inner, capacity=limit * inner, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    passage = parameter(2 / T, nonnegative=True)
    load = cycle(rate=capture * cargo * free,
                 per_cycle=[spend(1, cargo), move(1, free, outer)])
    enter = flow(source=outer, target=inner, rate=passage * outer, publish_total=True)
    leave = flow(source=inner, target=outer, rate=passage * inner, publish_total=True)


outer = cell.stock(cytosol, "unc119b_nphp3", U)
transit = LoadedTransit(cargo=cargo, free=carrier, outer=outer, inner=loaded)
parts: tuple[Component, ...] = (transit,)
# Both loaded states hold one cargo and one carrier until displacement.
start: dict[Stock, Quantity] = {outer: 0 * U}
