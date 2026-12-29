"""CCT-assisted TAF5 release links TAF4 to cytosolic core-TFIID.

O00268 PMC6292499 supports a TAF5-6-9 module and CCT checkpoint
in human cells. Require TAF6-9 before productive CCT release, then
recruit a shared TAF4-12 pair. PMID 23292512 supports a twofold
symmetric core. Match two pentamers with one TAF3-10 and the
remaining TAF1 and TAF8-10 set before l04_taf11_13 TBP placement.
This is a bookkeeping order, not evidence for isolated free core.

Supply the smaller remaining sets instead of equivalent l04_taf3
partner input. Vary TAF4 message at fixed TAF12 and TAF5 templates.
Track CCT availability, TAF11:13:TBP capture and TAF1-dependent
CCND1 acetylation. One occupied cage holds one TAF5. Each completed
scaffold contains two copies of TAF4,5,6,9,12 and two TAF10.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_taf3 as three, l04_taf12 as four
from runs.contributions.l02_ccne1 import cct, atp_c, adp_c, phosphate_c
from runs.contributions.l04_taf11_13 import Access, CapPartner, TbpPlacement, taf_supply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TafCheckpoint(Component):
    source = (
        "PMC6292499. Borrow cyclin E1 CCT capture 3/(U T) and "
        "1/T release at unit ATP and partner. Use one effective ATP "
        "as lower bound for a productive pass with no retries."
    )
    chain: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(3 / (U * T), nonnegative=True)
    off = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=k * chain * cage, per_cycle=[move(1, chain, held), spend(1, cage)])
    release = cycle(rate=off * held * pair * atp,
                    per_cycle=[move(1, held, trimer), spend(1, pair), form(1, cage),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


five, f_rules, f_start = taf_supply("taf5")
six, s_rules, s_start = taf_supply("taf6")
nine, n_rules, n_start = taf_supply("taf9")
held, pair, trimer, pentamer, rest, ready = states = tuple(cell.stock(cytosol, key, U) for key in (
    "cct_taf5", "taf6_taf9", "taf5_taf6_taf9", "taf4_5_6_9_12",
    "taf1_8_10_sets", "taf1_3_8_10x2_sets",
))
parts: tuple[Component, ...] = (
    *f_rules, *s_rules, *n_rules,
    CapPartner(cap=six, partner=nine, occupied=pair, association=1 / (U * T)).named("taf6_9_pair"),
    TafCheckpoint(chain=five, cage=cct, held=held, pair=pair, trimer=trimer,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    CapPartner(cap=trimer, partner=four.paired, occupied=pentamer,
               association=1 / (U * T)).named("taf4_core_pentamer"),
    TbpPlacement(module=three.pair, partners=rest, product=ready).named("taf4_core_complement"),
    four.CoreScaffold(paired=pentamer, remaining=ready, scaffold=four.early.rest).named("taf4_core_delivery"),
    Access(pool=pair).named("taf6_9_access"),
    Access(pool=pentamer).named("taf4_pentamer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start.update(f_start)
start.update(s_start)
start.update(n_start)
