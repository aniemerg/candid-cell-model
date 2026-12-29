"""An alternative SNAI1 tether hands CDH1 to the PRC2 memory route.

R-HSA-9764752, PMID 10655587 and PMC2493371 support SNAI1 binding
and PRC2 recruitment in developmental repression. Assume one SNAI1
per accessible site before recruitment, mutually exclusive with the
AJUBA route. Lump SNAI1 release into successful PRC2 handoff. Reserve
the older direct competence parameter for other tethers, default zero.

At fixed SNAI1, AJUBA now competes with formation of a PRC2 substrate.
Count one promoter in each state including post-transfer K27me3.
Only the existing l07_cdh1_k27 step spends SAM. Without writing, an
occupied promoter can return directly to the basal CDH1 RNA route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l01_ajuba import factor
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_cdh1_prc2 import occupied, vacant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import bound2, cell, nucleus


class Snai1Tether(PromoterBinding):
    source = "O95863. Borrow ZEB2 1/(U T) open-dependent association and 2 T residence."


class Snai1Handoff(Component):
    source = "PMC2493371. Assume the same encounter rate as competent direct PRC2 recruitment."
    tether: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=k * tether * writer,
                     per_cycle=[move(1, tether, promoter), spend(1, writer), form(1, released)],
                     publish_extent=True)


tether = cell.stock(nucleus, "cdh1_snai1_tether", U)
parts: tuple[Component, ...] = (
    Snai1Tether(free=factor, vacant=vacant, bound=tether, opened=ac.opened, closed=ac.closed),
    Snai1Handoff(tether=tether, writer=bound2, promoter=occupied, released=factor),
    RemodelerAccess(pool=factor).named("snai1_access"),
    RemodelerAccess(pool=tether).named("snai1_tether_access"),
)
start: dict[Stock, Quantity] = {tether: 0 * U}
