"""At matched TYMS supply compare the FPGS pulse against immediate
DHFR return to SHMT1. Keep each incomplete tail if ATP runs out.
Count one folate per molecule, n-1 added glutamates per Glu-n tail
and one ATP to ADP plus Pi per addition. Reduced pentaglutamate stays
distinct from monoglutamate THF pending tail-specific downstream use.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_dhfr import FolateRecovery, active as reductase
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_fpgs import active
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DhfExtension(Component):
    source = (
        "MAR08105. Purified human cytosolic FPGS accepts DHF PMID "
        "8662720. Assume distributive additions with equally weighted "
        "tails competing for one pool. Borrow l06_fpgs 1 U midpoints "
        "and 1/T ceiling in the low-THF limit. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = (turnover * enzyme / (1 * U + one + two + three + four)
             * glu / (1 * U + glu) * atp / (1 * U + atp))
    add_2 = cycle(rate=_rate * one, per_cycle=[
        move(1, one, two), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_3 = cycle(rate=_rate * two, per_cycle=[
        move(1, two, three), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_4 = cycle(rate=_rate * three, per_cycle=[
        move(1, three, four), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_5 = cycle(rate=_rate * four, per_cycle=[
        move(1, four, five), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)


class LongTailReduction(FolateRecovery):
    source = (
        "Borrow P00374 dilute 1/(U² T) coefficient from l05_dhfr for "
        "DHF-Glu5, assuming no length discrimination at low occupancy. "
        "Reduce the core only. Intermediate reductions omitted."
    )


tails = tuple(cell.stock(cytosol, f"dhf_glu{n}", U) for n in range(2, 6))
thf5 = cell.stock(cytosol, "thf_glu5", U)
extension = DhfExtension(enzyme=active, one=dhf, two=tails[0], three=tails[1], four=tails[2],
                         five=tails[3], glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c)
recovery = LongTailReduction(enzyme=reductase, substrate=tails[3], product=thf5, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (extension, recovery, Access(pool=dhf).named("cytosolic_dhf_access"))
start: dict[Stock, Quantity] = {pool: 0 * U for pool in (*tails, thf5)}
