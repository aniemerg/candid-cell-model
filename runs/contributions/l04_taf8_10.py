"""doi:10.1038/ncomms7011. Human cytosolic TAF8:10 recruits TAF2,
with import mediated by TAF8. Resolve a supplemental 1:1:1 module.
Lump importin transit and subsequent nuclear recruitment with capture
by an otherwise ready TFIID set including TAF7 and the second TAF10.
This allotment excludes the TAF8-bound TAF10 and is distinct from
the older cytosolic set already containing TAF8. Nuclear SETD7
substrate remains separate.

Compare TAF10 RNA amounts at matched TAF8 and TAF2 for ribosome
use and TAF2 availability for the original route. Track one TAF2
from either route per TAF7-inhibited product and activated TFIID.
Count one extra TAF10 in each dimer, trimer and new holo-complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_taf27 as target
from runs.contributions.l04_taf11_13 import taf_supply
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TafModuleImport(Component):
    source = "Borrow 1 T unit-partner assembly and delivery times from TAF11:13."
    pair: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * pair * second,
                    per_cycle=[move(1, pair, trimer), spend(1, second)])
    deliver = cycle(rate=capture * trimer * remaining,
                    per_cycle=[move(1, remaining, product), spend(1, trimer)], publish_extent=True)


eight, left, initial_left = taf_supply("taf8")
ten, right, initial_right = taf_supply("taf10")
pair = cell.stock(cytosol, "taf8_taf10", U)
trimer = cell.stock(cytosol, "taf2_taf8_taf10", U)
remaining = cell.stock(nucleus, "tfiid_without_taf2_8_10_module", U)
parts: tuple[Component, ...] = (
    *left, *right,
    Access(pool=pair).named("taf8_taf10_access"),
    # Assume 1 T unit capture and 2 T residence as for TAF11:13.
    CapPartner(cap=eight, partner=ten, occupied=pair, association=1 / (U * T)).named("taf8_taf10_pair"),
    TafModuleImport(pair=pair, second=target.targets["taf2"][3], trimer=trimer,
                    remaining=remaining, product=target.inhibited),
)
start: dict[Stock, Quantity] = {pair: 0 * U, trimer: 0 * U, remaining: 0 * U}
start.update(initial_left)
start.update(initial_right)
