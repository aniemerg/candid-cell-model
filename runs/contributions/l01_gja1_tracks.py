"""Compare direct tethering with cytoplasmic track-assisted Cx43 delivery.

Count six GJA1 monomers per moving carrier. Keep one lattice site in
each transit state, including its original acetylation status. Compare
exocyst loading and KRIT1 capture with and without track association.
Use the existing fusion reaction and never supply the neighboring cell.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_atat1 import marked
from runs.contributions.l11_exocyst import free
from runs.contributions.l11_gja1 import mobile, held, delivery
from runs.contributions.l12_krit_tracks import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrackDelivery(Component):
    source = (
        "R-HSA-190520, PMID 20038810 supports EB1-dependent Cx43 delivery "
        "in myocardium. Assume permissive EB1, one track opportunity per "
        "mobile hexamer, equal access on modified and bare lattice. "
        "Retain the existing direct route for proximal vesicles. Borrow "
        "KRIT1 capture and off scales and GJA1 tether rate. Pool motor "
        "travel with terminal capture without resolving motor ATP use."
    )
    cargo: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(moving, capacity=ceiling * moving, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=association * track * cargo,
                 per_cycle=[move(1, cargo, moving), spend(1, track)])
    drop = cycle(rate=off * moving,
                 per_cycle=[move(1, moving, cargo), form(1, track)])
    arrive = cycle(
        rate=delivery.capture * tether * moving,
        per_cycle=[move(1, moving, delivered), spend(1, tether), form(1, track)], publish_extent=True,
    )


class CarrierAccess(Component):
    source = "Allow one unit demand per T each for direct tether and both track states."
    cargo: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(cargo, capacity=ceiling * cargo, grant=proportional)


routes = tuple(
    TrackDelivery(cargo=mobile, track=track, moving=cell.stock(cytosol, "gja1_on_" + name, U),
                  tether=free, delivered=held).named("gja1_" + name)
    for track, name in ((sites, "bare_lattice"), (marked, "acetylated_lattice"))
)
parts: tuple[Component, ...] = (*routes, CarrierAccess(cargo=mobile))
start: dict[Stock, Quantity] = {route.moving: 0 * U for route in routes}
