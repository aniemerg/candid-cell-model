"""Q9BQB4, PMID 21471202 and doi:10.1038/s41467-020-19155-4.
One extracellular sclerostin spans E1 and E2 on the same LRP6.
Compare WNT1 capture and priming at fixed WNT1 with an optional
external pulse. DKK1 also uses E1. Use the same surface bookkeeping
as l02_dkk1. Compare without WNT3A because the shared free receptor
approximation excludes simultaneous E3/E4 engagement and could
overstate competition with that ligand.

Keep free plus occupied sclerostin fixed over the pulse. Count
occupied once with the other LRP6 states. Borrow DKK1 association
1/(U T) and release 0.5/T for comparison without mapping affinities
to U. No Kremen recruitment or uptake is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SostOccupancy(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * ligand * surface,
                 per_cycle=[spend(1, ligand), move(1, surface, occupied)], publish_extent=True)
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, surface), form(1, ligand)])


outside = cell.stock(cytosol, "external_sclerostin", U)
bound = cell.stock(cytosol, "surface_sost_lrp6", U)
parts: tuple[Component, ...] = (SostOccupancy(ligand=outside, surface=receptor, occupied=bound),)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
