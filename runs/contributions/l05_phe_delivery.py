"""Human-GEM 2.2.0 MAR05145. Follow tRNA(Phe) in the equation and
CPX-2208 in l06_phe_rs. LAT3 transports Phe (PMC3892292), assume
the same dilute permeability and equal volumes as for Ile. A closed
bath begins empty for efflux, or load it to compare PAH and charging.

Borrow the Ile terminal elongation cycle (R-HSA-156907/12/15) including
its rates in U and T, assuming equal decoding for both modified forms.
Allocate waiting particles from the existing ribosome budget. Count
Phe through all bound states and cumulative finish, including PAH use.
Each completion restores the same modified acceptor and one ribosome.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l06_ile_delivery as elongation
from runs.contributions.l05_lat3 import Lat3Transfer, lat3
from runs.contributions.l05_spr import phe
from runs.contributions.l06_phe_rs import bound, forms
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PheSelection(Component):
    source = "Assume 3/T accessible waiting 80S, matching ternary mobilization."
    pool: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


outside = cell.stock(cytosol, "outside_phenylalanine", U)
waiting = cell.stock(cytosol, "phenylalanine_waiting_80s", U)
states = {
    k: {stage: cell.stock(cytosol, f"phe_{k}_{stage}", U) for stage in
        ("occupied", "accommodated", "translocating", "moving", "terminal", "inactive_factor")}
    for k in forms
}
parts: tuple[Component, ...] = (
    Lat3Transfer(carrier=lat3, inside=phe, outside=outside).named("lat3_phe"),
    PheSelection(pool=waiting),
    *(elongation.IleDelivery(
        ternary=bound[k], waiting=waiting, empty=free, spent=elongation.inactive,
        phosphate=elongation.phosphate_c, donor=elongation.gtp, released=elongation.gdp,
        factor=elongation.e.active, recycled=elongation.tr.free, product=elongation.q.product,
        **states[k],
    ).named("deliver_phe_" + k) for k, free in forms.items()),
)
start: dict[Stock, Quantity] = {
    outside: 0 * U, waiting: 0 * U,
    **{s: 0 * U for group in states.values() for s in group.values()},
}
