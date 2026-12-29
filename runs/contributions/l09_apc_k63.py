"""R-HSA-5246693. PMID 22761442 reports K63-modified APC on
Axin in unstimulated HEK293 cells. PMID 23277359 implicates HECTD1.
Mark only assembled APC:Axin:CTNNB1. Model enhanced affinity in
the short-pulse limit of retained Axin after degron release. Keep
one APC, Axin and K63 package in each marked state. Compare Wnt
receptor access to Axin and beta-TrCP capture at equal HECTD1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l12_apc_axin as scaffold
from runs.contributions.l09_hectd1 import active, donor, PerRecognition
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApcRecognition(PerRecognition):
    source = "Borrow HSP90 capture and K63 package transfer 1/(U T) and 0.5/T escape."


class PersistentScaffold(Component):
    source = (
        "Match l12_apc_axin unit CTNNB1 capture with Axin prebound, "
        "0.5/T client release, CK1 priming in 1 T and three GSK3 "
        "transfers over 3 T at unit amounts. Omit APC editing in this pulse."
    )
    pair: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    degron: Stock = reads_amount(U)
    ck1: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=bind * pair * beta, per_cycle=[move(1, pair, complexed), spend(1, beta)])
    escape = cycle(rate=off * complexed, per_cycle=[move(1, complexed, pair), form(1, beta)])
    prime = cycle(rate=activity * ck1 * complexed * atp,
                  per_cycle=[move(1, complexed, primed), move(1, atp, adp)])
    finish = cycle(rate=activity * gsk * primed * atp / 3,
                   per_cycle=[move(1, primed, pair), form(1, degron), move(3, atp, adp)],
                   publish_extent=True)


held, pair, loaded, primed = (cell.stock(cytosol, key, U) for key in (
    "hectd1_apc_axin_beta", "k63_apc_axin", "k63_apc_axin_beta", "k63_apc_axin_beta_ps45"))
parts: tuple[Component, ...] = (
    ApcRecognition(ligase=active, client=scaffold.captured, bound=held, package=donor, tagged=loaded),
    Access(pool=held).named("hectd1_apc_access"),
    Access(pool=loaded).named("k63_apc_beta_access"),
    PersistentScaffold(pair=pair, beta=scaffold.beta, complexed=loaded, primed=primed,
                       degron=scaffold.degron, ck1=scaffold.ck1, gsk=scaffold.gsk3,
                       atp=scaffold.atp_c, adp=scaffold.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, pair, loaded, primed)}
