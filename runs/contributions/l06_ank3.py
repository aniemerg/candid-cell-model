"""Epithelial pulse of binding-competent CDH1 and signaling beta-catenin.
Compare nuclear KDM2A tagging at fixed CTNNB1 input with and without ANK3.
Count free, cadherin-bound, anchored and all nuclear CTNNB1 states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_kdm2a import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinRetention(Component):
    source = (
        "Reactome R-HSA-9934330, Kizhatil et al 2007 human bronchial "
        "epithelium. Resolve CTNNB1 alternative only. Assume one ANK3 "
        "retains one CDH1 complex until release. Short closed protein pulse "
        "with permissive spectrin. Restrict free CTNNB1 to nuclear-eligible "
        "material. Assume net 1/T import competing with 1/(U T) capture, "
        "2 T unanchored and 4 T anchored residence."
    )
    tail: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    detach = parameter(0.25 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * tail * beta, per_cycle=[spend(1, beta), move(1, tail, pair)])
    dissociate = cycle(rate=release * pair, per_cycle=[form(1, beta), move(1, pair, tail)])
    retain = cycle(rate=capture * scaffold * pair,
                   per_cycle=[spend(1, scaffold), move(1, pair, anchored)], publish_extent=True)
    free = cycle(rate=detach * anchored, per_cycle=[form(1, scaffold), move(1, anchored, pair)])
    enter = flow(source=beta, target=nuclear, rate=entry * beta, publish_total=True)


tail, beta, pair, ank3, anchored = (
    cell.stock(cytosol, name, U) for name in (
        "surface_cdh1", "free_ctnnb1", "cdh1_ctnnb1", "free_ank3", "cdh1_ctnnb1_ank3",
    )
)
parts: tuple[Component, ...] = (
    CadherinRetention(tail=tail, beta=beta, pair=pair, scaffold=ank3, anchored=anchored, nuclear=client),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, beta, pair, ank3, anchored)}
