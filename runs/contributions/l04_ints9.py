"""Q9NV88, PMID 39032489. Human assembly data support WDR73 and
BRAT1-assisted INTS9:11 import before nuclear INTS4 incorporation.
Resolve a supplemental route competing for existing WDR73-bound
INTS11. The original maturation exit retains implicit partner supply.
Assume rapid WDR73 return on import, BRAT1 return at INTS4 docking
and saturating IP6. No additional INTS11 or RNA is supplied here.

Compare 0 and 0.25 U extra INTS9 with BRAT1 and INTS4 matched for
WDR73 availability and U1 cleavage. Count one INTS9 and one INTS11
per imported and completed unit. Bound BRAT1 leaves the soluble pool
until INTS4 joins. Existing retirement handles all completed units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_wdr73 as early
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CleavageModule(Component):
    source = "Assume 1 T import and 1 T joining at 0.25 U partners as for WDR73 supply."
    client: Stock = reads_amount(U)
    wdr73: Stock = reads_amount(U)
    brat1: Stock = reads_amount(U)
    ints9: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    ints4: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    delivery = parameter(16 / (U * U * T), nonnegative=True)
    completion = parameter(4 / (U * T), nonnegative=True)
    enter = cycle(
        rate=delivery * client * brat1 * ints9,
        per_cycle=[move(1, client, imported), spend(1, brat1), spend(1, ints9), form(1, wdr73)],
    )
    mature = cycle(
        rate=completion * imported * ints4,
        per_cycle=[move(1, imported, enzyme), spend(1, ints4), form(1, brat1)],
        publish_extent=True,
    )


ints9 = cell.stock(cytosol, "available_ints9", U)
brat1 = cell.stock(cytosol, "available_brat1", U)
imported = cell.stock(nucleus, "brat1_ints9_ints11", U)
ints4 = cell.stock(nucleus, "available_ints4", U)
parts: tuple[Component, ...] = (
    Access(pool=early.bound).named("wdr73_ints11_access"),
    CleavageModule(client=early.bound, wdr73=early.wdr73, brat1=brat1, ints9=ints9,
                   imported=imported, ints4=ints4, enzyme=early.active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ints9, brat1, imported, ints4)}
