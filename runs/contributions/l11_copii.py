"""Track one optional cohort of newly made surface protein.

ER and Golgi are state labels within the shared cytosol bookkeeping.
The standard cohort starts at the surface. Preload ER cargo explicitly
for a biosynthetic pulse. Neither choice estimates endogenous abundance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cargo import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Budding(Component):
    source = (
        "R03 CPX-2360 Description, Complex properties and GO:1902953 "
        "(ECO:0005547, inferred). SEC24 binds cargo in a COPII coat. "
        "Represent each occupied transport slot as one cargo equivalent "
        "plus one reusable coat capacity unit. Participant multiplicities "
        "(0) are unresolved. PMID 16431369, live-cell ER exit site FRAP: "
        "SEC24 half-time 3.9 s measures exchange, not transit. Model "
        "reusable cargo-binding capacity separately from onward transit. "
        "Assume release twice as fast as transit to resolve both stages "
        "within the illustrative pulse. No conversion of seconds to T. "
        "All rates synthetic, nucleotide costs implicit."
    )
    cargo: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    release = parameter(1.6 / T, nonnegative=True)
    arrived: Stock = reads_amount(U)
    capture = parameter(0.9 / (U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    bud = cycle(
        rate=capture * cargo * capacity,
        per_cycle=[spend(1, cargo), spend(1, capacity), form(1, loaded)],
        publish_extent=True,
    )
    uncoat = cycle(
        rate=release * loaded,
        per_cycle=[spend(1, loaded), form(1, capacity), form(1, outbound)],
        publish_extent=True,
    )
    deliver = flow(source=outbound, target=arrived, rate=transit * outbound, publish_total=True)


class SurfaceDelivery(Component):
    source = (
        "R03 Q9ULW5 RAB26 row 756785 (IMP, Golgi to plasma membrane "
        "protein transport). Assume all tracked arrivals become accessible "
        "to the existing endocytic route after a single synthetic delay. "
        "Cargo identity and route selection are hypothetical."
    )
    arrived: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    expose = flow(source=arrived, target=exposed, rate=dispatch * arrived, publish_total=True)


er = cell.stock(cytosol, "er_surface_protein", U)
free = cell.stock(cytosol, "copii_available_capacity", U)
loaded = cell.stock(cytosol, "copii_loaded", U)
outbound = cell.stock(cytosol, "golgi_bound_surface_protein", U)
golgi = cell.stock(cytosol, "golgi_surface_protein", U)
export = Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi)
delivery = SurfaceDelivery(arrived=golgi, exposed=surface)
parts: tuple[Component, ...] = (
    export, delivery,
    # Many export routes bud against this one capacity pool (this cohort, the
    # SEC24C/D Q-set and cargo routes, and the per-cargo Budding instances in
    # other contributions). It carried no allocation policy, so simultaneous
    # demands were unbounded; the owner holds the single ceiling for it.
    Access(pool=free).named("copii_capacity_access"),
)
start: dict[Stock, Quantity] = {er: 0 * U, free: 1 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U}
