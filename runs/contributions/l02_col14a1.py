"""R-HSA-8944236. Intact human placental collagen XIV bound type VI
in vitro (PMC2119504). Restrict to accessible secreted tetramers and
assume one effective site per tetramer. No affinity or stoichiometry
inferred from the binding assay. Use the shared COPII route.

Vary COL14A1 at equal type VI chain input. Coat competition can affect
total secreted VI before binding affects free VI. Each complex counts
four of each VI chain and three COL14A1 chains. Assume 2 T secretion,
1/(U T) encounter and 4 T residence by analogy to type X retention.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col6 import secreted as vi
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXIVTrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944236. Borrow 1 U/T folding at 3 U of processed COL14A1."


class TypeXIVRetention(Component):
    source = __doc__
    cargo: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    secrete = flow(source=cargo, target=available, rate=transit * cargo)
    bind = cycle(rate=capture * available * tetramer,
                 per_cycle=[move(1, available, bound), spend(1, tetramer)], publish_extent=True)
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, available), form(1, tetramer)])


chain, folded, loaded, outbound, golgi, secreted, bound = states = tuple(
    cell.stock(cytosol, "col14a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "secreted", "bound_vi")
)
parts: tuple[Component, ...] = (
    TypeXIVTrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xiv_export"),
    TypeXIVRetention(cargo=golgi, available=secreted, tetramer=vi, bound=bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
