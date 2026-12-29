"""P20916. PMID 11279053 supports MAG interaction with neuronal
GT1b. PMC2377359 reports ganglioside-dependent MAG responses with
Rho kinase involvement in selected neurons. Model a neuronal surface
opposed by a finite external cohort of glial MAG binding sites. No
glial synthesis in this cell. Treat exposed pools as boundary tags.
Assume coupling to the existing RhoA GEF via implicit transducers,
conditional on a responsive neuron. No universal receptor assignment.

At fixed Golgi GT1b vary ST8SIA5 and compare occupied MAG and ROCK2
input. Count three sialates per GT1b in Golgi, surface and bound,
four per GQ1b. Each occupied unit holds one MAG site. GDP is displaced
on loading and RhoA-GTP follows existing hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal, gef
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l11_st8sia5 import gt1b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalContact(Component):
    source = __doc__
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    # Borrow 0.5/T effective Golgi export, allow 2/T joint lipid
    # access. Assume unit encounter and 2 T residence. Cap extra
    # exchange at the original GEF rate, half response at 1 U contact.
    limit = parameter(2 / T, nonnegative=True)
    access = share(golgi, capacity=limit * golgi, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=bind * surface * sites,
                   per_cycle=[move(1, surface, occupied), spend(1, sites)])
    detach = cycle(rate=off * occupied,
                   per_cycle=[move(1, occupied, surface), form(1, sites)])
    signal = cycle(rate=activity * gef * inactive * gtp * occupied / (1 * U + occupied),
                   per_cycle=[move(1, inactive, active), move(1, gtp, gdp)], publish_extent=True)


surface = cell.stock(cytosol, "axonal_surface_gt1b", U)
sites = cell.stock(cytosol, "external_mag_sites", U)
occupied = cell.stock(cytosol, "axonal_gt1b_mag_contact", U)
parts: tuple[Component, ...] = (
    SurfaceDelivery(arrived=gt1b, exposed=surface).named("gt1b_export"),
    AxonalContact(golgi=gt1b, surface=surface, sites=sites, occupied=occupied,
                  gef=gef, inactive=membrane, active=signal, gtp=gtp, gdp=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, sites, occupied)}
