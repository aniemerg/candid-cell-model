"""Q6ZT62 GO:1990450 IDA. PMID 23223568 links polyubiquitin
binding by brain BGIN to membrane RAC1 inactivation. Select a
conditional neuronal pool with access to free linear Ub4 from UBC.
That chain length and origin are proxies. Assume recruitment limits
GAP access to membrane RAC1. Count four ubiquitins per occupied
complex until release to USP5 and OTULIN. Follow PAK3 activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubc import long
from runs.contributions.l12_kalrn import rac, inactive, phosphate_c
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChainRecruitment(InhibitorBinding):
    source = (
        "Assume one exposed chain recruits one BGIN with 1 T capture "
        "at unit partner and 2 T residence. Bound chain protected."
    )


class BarginReset(Component):
    source = (
        "Assume 1/T at unit bound GAP, four times Kalirin cohort "
        "intrinsic hydrolysis. Retain GDP on RAC1 and buffer water."
    )
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * gap * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


bgin = cell.stock(cytosol, "free_bargin", U)
bound = cell.stock(cytosol, "membrane_bargin_ub4", U)
parts: tuple[Component, ...] = (
    ChainRecruitment(inhibitor=bgin, partner=long[4], bound=bound),
    BarginReset(gap=bound, active=rac, resting=inactive, pi=phosphate_c),
    Access(pool=bgin).named("bargin_access"),
    synthesis(bgin, 0 * U / T, source="Optional neuronal BGIN supply."),
    degradation(bgin, 0.1 / T, source="Borrow Kalirin 10 T lifetime for idle GAP."),
)
start: dict[Stock, Quantity] = {bgin: 0 * U, bound: 0 * U}
