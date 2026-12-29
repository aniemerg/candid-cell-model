"""P01185. Export signal-cleaved neuronal proAVP into immature granules.

PMID 28122547 supports concentration-dependent assembly of normal
provasopressin during sorting. Use pairwise nucleation in the TGN as
a minimal effective order, not a granule size. Assume permissive
folding, glycosylation and transport receptors. Charge a generic COPII
slot per chain without requiring direct contact with SEC24.

At fixed COPII and competing neuronal surface cargo vary CLOCK-driven
AVP input. Follow coat recycling, arrival of the competing cargo and
new granule contents. One chain equivalent retains the AVP, neurophysin
II and copeptin portions together through sorting. No cleavage, release
or delivery to renal receptors is implied by neuronal granule entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_avp import processed
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProAvpSorting(Component):
    source = (
        "Assume 0.5/T packaging hazard at unit proAVP as in proglucagon "
        "transit, with two chains committed per encounter. No reverse flux "
        "from immature granules over this pulse."
    )
    golgi: Stock = reads_amount(U)
    packaged: Stock = reads_amount(U)
    nucleation = parameter(0.25 / (U * T), nonnegative=True)
    sort = cycle(rate=nucleation * golgi * golgi, per_cycle=[move(2, golgi, packaged)],
                 publish_extent=True)


loaded, outbound, golgi, granule = states = tuple(cell.stock(cytosol, "proavp_" + key, U)
    for key in ("copii", "outbound", "tgn", "immature_granule"))
parts: tuple[Component, ...] = (
    Budding(cargo=processed, capacity=free, loaded=loaded,
            outbound=outbound, arrived=golgi).named("proavp_export"),
    ProAvpSorting(golgi=golgi, packaged=granule),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
