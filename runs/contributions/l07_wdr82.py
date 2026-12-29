"""Q6UXN9. PMC2915683 identifies the human PNUTS-TOX4-WDR82-PP1
complex and CTD phosphatase activity. Use the same PPP1CA and
effective Ser5P reporter as l04_pnuts. Resolve a single TOX4 and
WDR82 binding unit per PNUTS-PP1. Lump scaffold contacts without
postulating a direct TOX4-WDR82 interaction or fixed binding order.

Vary TOX4 at fixed PNUTS and capped early-termination RNA. Follow
WDR82 left for ZC3H4, cap remnant release and Pol II recovery.
Assembly can retain PP1 beyond the usual PNUTS exchange interval.
Hold activity per PP1 constant. One phosphate returns per recycled
polymerase. Count the new state in all four subunit inventories.
Closed TOX4 and WDR82 cohorts over this competition window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_pnuts as p
from runs.contributions.l04_zc3h4 import wdr82
from runs.contributions.l07_nurd_bridge import NuRDBridge
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PtwAssembly(NuRDBridge):
    source = "Assume 1/(U² T) joint encounter and 2 T residence as for other nuclear ternary contacts."


class PtwRecovery(Component):
    source = "Borrow 1/(U T) PNUTS reset, buffered water and rapid nuclear phosphate exchange."
    enzyme: Stock = reads_amount(U)
    terminating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * terminating,
                  per_cycle=[move(1, terminating, free), form(1, pi)], publish_extent=True)


tox4 = cell.stock(nucleus, "available_tox4", U)
assembled = cell.stock(nucleus, "pnuts_tox4_wdr82_ppp1ca", U)
parts: tuple[Component, ...] = (
    PtwAssembly(available=p.active, mbd=tox4, gatad=wdr82, bound=assembled),
    RemodelerAccess(pool=wdr82).named("wdr82_partner_access"),
    RemodelerAccess(pool=p.active).named("pnuts_pp1_access"),
    PtwRecovery(enzyme=assembled, terminating=p.terminating, free=ac.free, pi=p.phosphate_c),
)
start: dict[Stock, Quantity] = {tox4: 0 * U, assembled: 0 * U}
