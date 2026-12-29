"""R-HSA-5694428. Which lysosomal precursor receives an LMAN1 slot?

PMID 17010120 supports procathepsin C recognition by ERGIC-53
without an obligatory MCFD2 cofactor. Select a folded ER precursor
with an exposed high-mannose site. Retain one effective receptor
unit per cargo in the convention of l02_lman1 without inferring
monomeric transport. Track through COPII and ERGIC release to the
Golgi, before glycan sorting or protease activation. No assumed
interchangeability of LMAN1 with resident VIPL.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman1 import active, empty, forward
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProcathepsinTransport(Component):
    source = (
        "Match procathepsin Z unit capture, 1 T ERGIC release and "
        "0.8/T onward transport. Assume permissive calcium and pH. "
        "Reuse existing receptor access and ARF1-COPI return."
    )
    lectin: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    bind = cycle(rate=capture * lectin * client,
                 per_cycle=[spend(1, lectin), move(1, client, held)])
    unload = cycle(rate=off * arrived,
                   per_cycle=[move(1, arrived, released), form(1, empty)], publish_extent=True)
    deliver = flow(source=released, target=golgi, rate=transit * released)


client, bound, loaded, outbound, arrived, released, golgi = states = tuple(
    cell.stock(cytosol, prefix + "_proctsc", U) for prefix in (
        "er", "er_lman1", "copii_lman1", "outbound_lman1", "ergic_lman1", "ergic", "golgi",
    )
)
parts: tuple[Component, ...] = (
    ProcathepsinTransport(lectin=active, client=client, held=bound, arrived=arrived,
                          empty=empty, released=released, golgi=golgi),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded,
                    outbound=outbound, arrived=arrived).named("proctsc_exit"),
)
# Compare procathepsin Z delivery under matched receptor and COPI
# inputs with increasing CTSC. Every stage carries one precursor.
# Bound through arrived retain one lectin. Loaded alone holds coat.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
