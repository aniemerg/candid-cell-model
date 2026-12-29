"""Reactome R-HSA-2395257, Bailey & Peach (PMID 5723342).
Extracellular allysine and helical hydroxylysine form one labile
deH-HLNL aldimine with loss of water. Count sites on adjacent type I
molecules. Assume buffered water, 0.25/(U T) effective alignment as in
l02_aldol, illustrative 4 T hydrolysis lifetime and 2/T access limits.

Each occupied link subtracts one aldehyde from aldol formation and
one helical site from hydroxyallysine condensation. Add one link to
each corresponding site balance. Glycosylated acceptors stay distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_bmp1 import aldehyde
from runs.contributions.l02_hydroxyallysine import helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenAldimine(Component):
    source = __doc__
    aldehyde: Stock = reads_amount(U)
    helix: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    encounter = parameter(0.25 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    tips = share(aldehyde, capacity=limit * aldehyde, grant=proportional)
    sites = share(helix, capacity=limit * helix, grant=proportional)
    condense = cycle(rate=encounter * aldehyde * helix,
                     per_cycle=[move(1, aldehyde, link), spend(1, helix)], publish_extent=True)
    reverse = cycle(rate=hydrolysis * link,
                    per_cycle=[move(1, link, aldehyde), form(1, helix)], publish_extent=True)


link = cell.stock(cytosol, "extracellular_collagen_i_deh_hlnl", U)
route = CollagenAldimine(aldehyde=aldehyde, helix=helix, link=link)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {link: 0 * U}
