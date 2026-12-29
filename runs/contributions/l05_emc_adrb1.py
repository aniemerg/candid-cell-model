"""Resolve a beta1 receptor cohort after SRP delivery to EMC.

R-HSA-9986721. PMID 30415835 reconstitution supports EMC insertion of
beta1AR TMD1 followed by Sec61 for the next helix. Use the existing
SEC61-TRAP sites as available translocons without assuming TRAP dependence.
For the selected cohort, turn off generic l06_srpemc.targeting.insertion,
direct Sec61 capture and other generic bypasses, then set handoff to
1/(U T). Zero handoff preserves the original generic cargo assignment.

Compare matched SRP pulses with limiting versus abundant translocon.
Count EMC in the original inserting state until handoff. Each new bound
state holds one ribosome and site. Follow receptor through COPII to the
agonist-occupied surface pool under sustained agonist, then Gs exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_emc import available
from runs.contributions.l06_adrb1 import surface
from runs.contributions.l06_srpemc import inserting
from runs.contributions.l06_srpsec61 import site
from runs.contributions.l11_lat2 import leucine
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransloconHandoff(Component):
    source = (
        "Assume a direct exchange with no free intermediate. Allow two "
        "insertase departures per pool per T. Match l06_srpsec61's one "
        "limiting leucine equivalent and 1/T completion at 1 U leucine. "
        "Remaining helices and folding are lumped into completion."
    )
    inserting: Stock = reads_amount(U)
    insertase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(inserting, capacity=ceiling * inserting, grant=proportional)
    handoff = parameter(0 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=handoff * inserting * site,
                     per_cycle=[move(1, inserting, occupied), spend(1, site), form(1, insertase)],
                     publish_extent=True)
    finish = cycle(rate=completion * occupied * amino,
                   per_cycle=[move(1, occupied, ribosome), form(1, site), spend(1, amino), form(1, receptor)],
                   publish_extent=True)


bound, er, loaded, outbound, golgi = (
    cell.stock(cytosol, "adrb1_" + state, U)
    for state in ("sec61_80s", "er", "loaded", "outbound", "golgi")
)
route = TransloconHandoff(inserting=inserting, insertase=available, site=site, occupied=bound,
                          ribosome=free, amino=leucine, receptor=er)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("adrb1_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("adrb1_delivery")
parts: tuple[Component, ...] = (route, export, delivery)
start: dict[Stock, Quantity] = {x: 0 * U for x in (bound, er, loaded, outbound, golgi)}
