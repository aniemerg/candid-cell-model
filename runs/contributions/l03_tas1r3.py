"""Q7RTX0 505988 and 505998. PMID 19587085 tested the human
TAS1R1/TAS1R3 receptor in a functional expression assay. Resolve the
umami heterodimer with one effective glutamate site. No isolated TAS1R3
activation. Omit nucleotide potentiation and downstream amplification.
Use the common extracellular glutamate pulse as a local fluid aliquot.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_eaat2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UmamiSites(Component):
    source = (
        "Assume stable ER pairs compete for one coat slot each. Borrow "
        "the GRM1 illustrative 1 U half-occupancy and 1 T residence to "
        "isolate changes in surface receptor abundance. Reversible ligand "
        "binding removes free substrate from EAAT2 until release."
    )
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=pairing * first * third,
                     per_cycle=[spend(1, first), spend(1, third), form(1, complex_pool)])
    bind = cycle(rate=association * site * ligand,
                 per_cycle=[spend(1, site), spend(1, ligand), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, site), form(1, ligand)])


first = cell.stock(cytosol, "er_tas1r1", U)
third = cell.stock(cytosol, "er_tas1r3", U)
er, loaded, outbound, golgi, site, occupied = (
    cell.stock(cytosol, "umami_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
receptor = UmamiSites(first=first, third=third, complex_pool=er, site=site, ligand=outside, occupied=occupied)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("umami_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=site).named("umami_delivery")
# Owner policy for the glutamate-bound state, which l06_tas1r1 also draws on.
parts: tuple[Component, ...] = (
    receptor, export, delivery, Access(pool=occupied).named("umami_occupied_access"),
)
# Supply matched chain pulses in the taste-cell context. No background inferred.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (first, third, er, loaded, outbound, golgi, site, occupied)
}
