"""MAR04056. A dTMP exit before DTYMK.

TYMS and ASMTL supply dTMP. Free cytosolic thymidine rejoins the
CNT3 inward pool. TK1 rephosphorylation costs one ATP per return,
leaving one ADP and one phosphate. Count the thymidine skeleton
through the free and phosphorylated states. No mitochondrial pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_mthfr import dump, dtmp
from runs.contributions.l06_nt5c import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cnt3 import inside


class ThymidylateRelease(Component):
    source = (
        "Q8TCD5 substrate annotation by similarity, RHEA:11081. Use "
        "capacity remaining after dUMP at the l06_nt5c 1 U midpoint. "
        "Assume same 1/T turnover and twofold higher midpoint for dTMP, "
        "neglecting reciprocal inhibition at low dTMP. Buffer water."
    )
    sites: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * sites * (1 * U) / (1 * U + preferred) * substrate / (2 * U + substrate),
        per_cycle=[move(1, substrate, released), form(1, pi)], publish_extent=True,
    )


route = ThymidylateRelease(sites=active, preferred=dump, substrate=dtmp, released=inside, pi=phosphate_c)
parts: tuple[Component, ...] = (route, Access(pool=dtmp).named("cytosolic_dtmp_access"))
start: dict[Stock, Quantity] = {}
