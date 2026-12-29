"""Reactome R-HSA-2243931 (PMIDs 1348714, 5723342).
Pair an extracellular allysine with an adjacent unmodified lysine.
Supply eligible helical sites separately since ER processing merges
modification states before secretion. The oxidizable telopeptide pool
does not specify which neighboring helical sites remain unmodified.

Borrow l02_hlnl reversible condensation rates, 0.25/(U T) and 0.25/T,
with buffered water and the same allysine allocation. Add one per link
to each of the lysine and allysine balances. A lysine pulse competes
with both aldol and deH-HLNL formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_bmp1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysineAldimine(Component):
    source = __doc__
    aldehyde: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    encounter = parameter(0.25 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    condense = cycle(rate=encounter * aldehyde * lysine,
                     per_cycle=[move(1, aldehyde, link), spend(1, lysine)], publish_extent=True)
    dissociate = cycle(rate=hydrolysis * link,
                       per_cycle=[move(1, link, aldehyde), form(1, lysine)], publish_extent=True)


lysine = cell.stock(cytosol, "extracellular_collagen_i_helix_lys", U)
link = cell.stock(cytosol, "extracellular_collagen_i_deh_lnl", U)
route = LysineAldimine(aldehyde=aldehyde, lysine=lysine, link=link)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {lysine: 0 * U, link: 0 * U}
