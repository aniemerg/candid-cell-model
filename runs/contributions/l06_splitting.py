"""Follow an explicitly diverted ribosome set until the 60S chain is accessible."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Splitting(Component):
    source = (
        "R03 CPX-2656 Description (ECO:0005547, inferred) places ZNF598 "
        "recognition and ribosome ubiquitination before RQT (CPX-6642) "
        "dissociation and NEMF binding. Treat each step as an illustrative "
        "first-order delay. The mark identifies a ribosome state, distinct "
        "from subsequent chain tagging. Ubiquitin and energy are implicit. "
        "Reserve the matching 40S until the 60S is reusable."
    )
    stalled: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    recognition = parameter(3 / T, nonnegative=True)
    dissociation = parameter(3 / T, nonnegative=True)
    mark = flow(source=stalled, target=tagged, rate=recognition * stalled, publish_total=True)
    split = flow(source=tagged, target=accessible, rate=dissociation * tagged, publish_total=True)


stalled = cell.stock(cytosol, "stalled_80s", U)
tagged = cell.stock(cytosol, "tagged_stalled_80s", U)
waiting = cell.stock(cytosol, "stalled_60s_chains", U)
rqt = Splitting(stalled=stalled, tagged=tagged, accessible=waiting)
parts: tuple[Component, ...] = (rqt,)
# No existing stalled cohort in the illustrative initial condition.
start: dict[Stock, Quantity] = {stalled: 0 * U, tagged: 0 * U, waiting: 0 * U}
