"""Q7Z6J9, CPX-2707 and PMID 34584079. Resolve assembly of the two
human TSEN heterodimers before the existing nuclear tetramer step.
The noncatalytic subunit TSEN54 pairs with TSEN2. The other arm
pairs TSEN15 with TSEN34. Assign cleavage only to assembled enzymes.

Use free chains in place of preformed dimers at fixed starting
tetramer and compare Tyr exon production and CLP1 occupancy as
TSEN54 varies. Each dimer holds one of each partner. Each tetramer
and CLP1-bound form retains all four until whole-enzyme loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_tsen54 import first, second
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TsenDimer(Component):
    source = "Assume 1 T association at unit partner and 2 T residence before tetramerization."
    scaffold: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=on * scaffold * nuclease,
                 per_cycle=[spend(1, scaffold), spend(1, nuclease), form(1, pair)], publish_extent=True)
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(1, scaffold), form(1, nuclease)])


chains = {i: cell.stock(nucleus, f"free_tsen{i}", U) for i in (2, 54, 15, 34)}
parts: tuple[Component, ...] = (
    TsenDimer(scaffold=chains[54], nuclease=chains[2], pair=first).named("tsen54_pairing"),
    TsenDimer(scaffold=chains[15], nuclease=chains[34], pair=second).named("tsen15_pairing"),
    Access(pool=first).named("tsen2_tsen54_access"),
    Access(pool=second).named("tsen15_tsen34_access"),
    *(rule for i, s in chains.items() for rule in (
        Access(pool=s).named(f"tsen{i}_access"),
        synthesis(s, 0 * U / T, source="Optional free chain delivery."),
        degradation(s, 0.1 / T, source="Assume 10 T free lifetime like RTCB."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in chains.values()}
