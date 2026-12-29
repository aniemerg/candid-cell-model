"""Q2VWP7 GO:0098609. PMID 21129372 L-cell aggregation supports
homophilic adhesion. Extrapolate to a hypothetical human contact.
Use a finite opposed patch as boundary input, without modeling a
second cell. Follow a preformed ER pulse before turnover or uptake.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProtogeninContact(Component):
    source = (
        "Assume conventional export with unit coat cost and the WNT3A "
        "post-Golgi 2 T transit. Use a single effective trans pair, "
        "1 T capture at unit partner and 2 T mean lifetime. Ignore avidity."
    )
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=golgi, target=surface, rate=transit * golgi)
    engage = cycle(rate=binding * surface * opposed,
                   per_cycle=[spend(1, surface), spend(1, opposed), form(1, pair)],
                   publish_extent=True)
    separate = cycle(rate=release * pair,
                     per_cycle=[spend(1, pair), form(1, surface), form(1, opposed)])


cargo, loaded, outbound, golgi, surface, opposed, pair = (
    cell.stock(cytosol, name, U) for name in (
        "er_prtg", "copii_prtg", "outbound_prtg", "golgi_prtg", "surface_prtg",
        "opposed_prtg", "trans_prtg_pair",
    )
)
export = Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("prtg_export")
contact = ProtogeninContact(golgi=golgi, surface=surface, opposed=opposed, pair=pair)
parts: tuple[Component, ...] = (export, contact)
# At unit cargo and opposed inputs compare with concurrent WLS cargo.
# Pair counts once toward each face. Local total includes all transit
# states, while opposed + pair counts the fixed external patch.
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, loaded, outbound, golgi, surface, opposed, pair)}
