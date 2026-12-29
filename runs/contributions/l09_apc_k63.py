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
from runs.contributions.l11_sec16_coat import kinase as delta
from runs.contributions.l09_b56a import holo
from runs.contributions.l10_nak import phosphate_c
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
    complete: Stock = reads_amount(U)
    handed: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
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
    # R-HSA-195280, PMIDs 15327768 and 15327769 structural displacement model.
    # Six effective repeat 3 transfers below followed
    # by client handoff without losing Axin from the scaffold. Use
    # rapidly exchanging B56A-associated PP2A as a candidate reset (B56-APC interaction,
    # doi:10.1016/S1359-6101(00)00011-3). Identity and order assumed.
    reset = parameter((1 / 6) / (U * T), nonnegative=True)
    finish = cycle(rate=activity * gsk * primed * atp / 3,
                   per_cycle=[move(1, primed, complete), move(3, atp, adp)],
                   publish_extent=True)
    # Six sequential hydrolyses lumped at 1 T each at 1 U PP2A.
    # Six Pi return, four remain on CTNNB1.
    unload = cycle(rate=reset * phosphatase * handed,
                   per_cycle=[move(1, handed, pair), form(1, degron), form(6, pi)], publish_extent=True)


class RepeatThreeMark(Component):
    source = (
        "R-HSA-195275. PMID 16753179 calorimetry favors repeat 3. "
        "PMID 17910481 peptide studies motivate CK1delta and GSK3. "
        "Choose one serial path S1505, S1501, S1504, S1507, S1510, S1503. "
        "Assume mobile access of Golgi-accessible CK1delta, no early "
        "release and unit 1/(U² T) transfer as for CTNNB1. Handoff "
        "occurs at the last transfer, not a measured threshold."
    )
    kinase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * before * atp,
                 per_cycle=[move(1, before, after), move(1, atp, adp)], publish_extent=True)


complete = cell.stock(cytosol, "k63_apc_axin_bound_beta_four_p", U)
handed = cell.stock(cytosol, "k63_phospho_apc_bound_beta_four_p_axin", U)
held, pair, loaded, primed = (cell.stock(cytosol, key, U) for key in (
    "hectd1_apc_axin_beta", "k63_apc_axin", "k63_apc_axin_beta", "k63_apc_axin_beta_ps45"))
series = (complete, *(cell.stock(cytosol, f"k63_apc_r3_{i}p_beta_four_p", U) for i in range(1, 6)), handed)
parts: tuple[Component, ...] = (
    *(RepeatThreeMark(kinase=k, before=series[i], after=series[i+1],
                      atp=scaffold.atp_c, adp=scaffold.adp_c).named(f"apc_r3_transfer_{i+1}")
      for i, k in enumerate((delta, scaffold.gsk3, delta, delta, delta, scaffold.gsk3))),
    ApcRecognition(ligase=active, client=scaffold.captured, bound=held, package=donor, tagged=loaded),
    Access(pool=held).named("hectd1_apc_access"),
    Access(pool=loaded).named("k63_apc_beta_access"),
    PersistentScaffold(pair=pair, beta=scaffold.beta, complexed=loaded, primed=primed,
                       complete=complete, handed=handed, phosphatase=holo, pi=phosphate_c,
                       degron=scaffold.degron, ck1=scaffold.ck1, gsk=scaffold.gsk3,
                       atp=scaffold.atp_c, adp=scaffold.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, pair, loaded, primed, *series)}
