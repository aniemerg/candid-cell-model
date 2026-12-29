"""R-HSA-2467716. PMID 17012237 reports reduced dystroglycan
binding with agrin splice inserts. Compare extracellular Z+ and Z-
at fixed Y status on a recipient myofiber. Do not turn the l06_agrn
neuronal Golgi cohort into autocrine muscle secretion. The two ligand
pulses represent arrivals from the extracellular boundary.

Use the single accessible matriglycan contact on the l02_sspn DAG1
complex and l02_sarcolemma allocation. Assume calcium buffered and
no simultaneous laminin-211 occupancy. Borrow 1/(U T) capture and
0.1/T release for Z-, assume twofold slower Z+ capture to encode
only the experimental direction. Track receptor in both complexes,
laminin docked and bridged states, and free surface. Each agrin
isoform remains free or bound. No extrapolation of liver turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_sspn import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AgrinDystroglycan(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    plus: Stock = reads_amount(U)
    minus: Stock = reads_amount(U)
    bound_plus: Stock = reads_amount(U)
    bound_minus: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    bind_plus = cycle(rate=relative * capture * plus * receptor,
                      per_cycle=[move(1, plus, bound_plus), spend(1, receptor)], publish_extent=True)
    bind_minus = cycle(rate=capture * minus * receptor,
                       per_cycle=[move(1, minus, bound_minus), spend(1, receptor)], publish_extent=True)
    release_plus = cycle(rate=off * bound_plus,
                         per_cycle=[move(1, bound_plus, plus), form(1, receptor)])
    release_minus = cycle(rate=off * bound_minus,
                          per_cycle=[move(1, bound_minus, minus), form(1, receptor)])


plus, minus, bound_plus, bound_minus = states = tuple(
    cell.stock(cytosol, "sarcolemma_agrn_" + label, U)
    for label in ("zplus", "zminus", "zplus_dag1", "zminus_dag1")
)
route = AgrinDystroglycan(receptor=surface, plus=plus, minus=minus,
                          bound_plus=bound_plus, bound_minus=bound_minus)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
