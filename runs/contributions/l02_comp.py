"""R-HSA-2424252. Select type II collagen. PMID 17716974 reports
accelerated fibrillogenesis with pentameric COMP and its absence from
mature fibrils. Resolve first recruitment and a second productive
encounter. This is a minimum pair model of the pentamer, not a
claim that only two arms bind. Hold divalent metals sufficient.

Assume 1/(U T) encounters as for biglycan and 1 T first residence.
Use shared free type II allocation. At matched inputs compare MMP13
capture and II/XI alignment. Count held once and incorporated twice
in type II trimer totals. Free plus held COMP changes only through
delivery and free loss. No baseline cartilage delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col2a1 import fibril
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class COMPAssembly(Component):
    source = __doc__
    pentamer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(pentamer, capacity=limit * pentamer, grant=proportional)
    occupied = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=association * pentamer * substrate,
                 per_cycle=[move(1, pentamer, held), spend(1, substrate)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, pentamer), form(1, substrate)])
    recruit = cycle(rate=association * held * substrate,
                    per_cycle=[move(1, held, pentamer), spend(1, substrate), form(1, pairs)],
                    publish_extent=True)


active = cell.stock(cytosol, "matrix_comp_pentamer", U)
held = cell.stock(cytosol, "matrix_comp_collagen_ii", U)
pairs = cell.stock(cytosol, "matrix_type_ii_fibril_pairs", U)
parts: tuple[Component, ...] = (
    COMPAssembly(pentamer=active, substrate=fibril, held=held, pairs=pairs),
    synthesis(active, 0 * U / T, source="Optional secretion of assembled COMP pentamers."),
    degradation(active, 0.05 / T, source="Assume extracellular free lifetime of 20 T like BMP1."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U, pairs: 0 * U}
