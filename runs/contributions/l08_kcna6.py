"""P17658 RHEA:29463. Optional mixed neuronal tetramer cohort.
PMID 21352098, recombinant channel currents in HEK cells, supports
attenuation of fast inactivation when Kv1.6 is adjacent to Kv1.4.
Represent the one Kv1.4, one Kv1.6 and two Kv1.2 cohort with that
property. No claim for native frequency or all subunit arrangements.

At fixed Kv1.4 compare transient homomers and sustained K exit after
adding Kv1.6 with Kv1.2 available. Each mixed tetramer retains its
chains from ER through surface delivery. The Na/K pump can recover
exported K. No net K creation or channel renewal over this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l03_kcna4 as shared
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SustainedKv(Component):
    source = (
        "Assume one T assembly at one available set of chains, pooling "
        "intermediates. Match Kv1.4 activation and permeability under "
        "fixed outward drive. Neglect slow inactivation before the end "
        "of the clamp. Share Kv1.4 chains at two pool equivalents/T."
    )
    two: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.5 / (U * U * T), nonnegative=True)
    activation = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * two * four * six,
                     per_cycle=[spend(2, two), spend(1, four), spend(1, six), form(1, er)],
                     publish_extent=True)
    gate = flow(source=closed, target=opened, rate=activation * closed)
    efflux = flow(source=inside, target=outside, rate=permeability * opened * inside,
                  publish_total=True)


two = cell.stock(cytosol, "kcna2_chain", U)
six = cell.stock(cytosol, "kcna6_chain", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "kv1246_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
route = SustainedKv(two=two, four=shared.single, six=six, er=er, closed=closed, opened=opened,
                    inside=shared.potassium_in, outside=shared.potassium_out)
export = shared.coat.Budding(cargo=er, capacity=shared.coat.free, loaded=loaded,
                             outbound=outbound, arrived=golgi).named("kv1246_export")
delivery = shared.coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("kv1246_delivery")
parts: tuple[Component, ...] = (
    route, export, delivery, Access(pool=shared.single).named("kcna4_chain_access"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (two, six, er, loaded, outbound, golgi, closed, opened)
}
