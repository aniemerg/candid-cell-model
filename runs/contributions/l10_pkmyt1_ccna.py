"""R-HSA-170116. Membrane Myt1 inhibits cytosolic cyclin A2-CDK1 on Thr14.

Supply the optional Myt1 pulse of l11_pkmyt1 with cytosolic cyclin
A2-CDK1 and compare FMNL2 phosphorylation, Bora and SGO1 priming, CDC25B
marking and APC docking of cyclin A2, which all read the active pair.
Myt1 also holds cyclin B-CDK1 there, so both cyclins now answer to one
Myt1 stock. Myt1 is read as the catalyst and is not sequestered by this
substrate. CDC25A restores the pair, so the cyclin E-CDK2 and nuclear
cyclin A2-CDK1 resets that use CDC25A are joined by a cytosolic one.
One full pass converts one ATP to ADP and phosphate. The inhibited form
keeps one cyclin and one CDK1 and is not docked by APC. Without Myt1 no
inhibited form is made. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_fmnl2 import enzyme as ccna_cdk1
from runs.contributions.l05_cdc25a import active as cdc25a
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pkmyt1 import enzyme as myt1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MytCyclinAHold(Component):
    source = (
        "Reactome R-HSA-170116, Q99640 with P20248 and P06493. Booher "
        "et al. 1997 J Biol Chem 272:22300 (PMID 9268380), human "
        "enzyme: Myt1 phosphorylates and inactivates Cdc2-containing "
        "cyclin complexes but not Cdk2 or Cdk4 complexes, and stays "
        "membrane-bound through the cell cycle. Timofeev et al. 2009 "
        "(PMID 19192479): CDC25A activates Cdk1/cyclin A, CDC25B does "
        "not. No rate is given for the cyclin A complex. "
        "Borrowed: 1/(U² T) transfer at unit Myt1 and ATP, the "
        "l11_pkmyt1 scale without its docking step, and the l05_cdc25a "
        "1/(U T) removal. "
        "Assumed: only Thr14 is resolved, as in l11_pkmyt1. CDC25A is "
        "tracked in the nucleus. It shuttles, and its nuclear amount "
        "is read here as the amount reaching the cytosolic form. "
        "Water is buffered."
    )
    myt1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    erase = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(
        rate=marking * myt1 * pair * atp,
        per_cycle=[move(1, pair, inhibited), move(1, atp, adp)], publish_extent=True,
    )
    recover = cycle(
        rate=erase * phosphatase * inhibited,
        per_cycle=[move(1, inhibited, pair), form(1, pi)], publish_extent=True,
    )


inhibited = cell.stock(cytosol, "ccna2_cdk1_pt14", U)
parts: tuple[Component, ...] = (
    MytCyclinAHold(myt1=myt1, pair=ccna_cdk1, inhibited=inhibited, phosphatase=cdc25a,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l10_pkmyt1_ccna2_cdk1_t14"),
    Access(pool=inhibited).named("l10_ccna2_cdk1_pt14_access"),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
