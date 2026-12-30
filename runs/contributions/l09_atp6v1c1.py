"""P21283. Human V-ATPase cryo-EM (PMID 33065002) supports
one C subunit per assembled pump. Select C1 for the endosomal
cohort, with no C2 competition. Treat spare V1 as a matched set
including C1. Timing of recruitment relative to V0 is assumed.
C1 survives pump cycling, including as part of a dissociated set.
PMIDs 35579278 and 29449567 give hepatocyte total 124000 copies
and half-lives 53.157/54.811 h. Neither assigns free C1 or maps T
to hours. Compare added C1 at fixed V1 remainder and V0 delivery
via the existing mRAVE ATP request and gross proton equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_atp6ap2 import v1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class C1Recruitment(Component):
    source = (
        "Borrow illustrative mRAVE assembly and release coefficients "
        "for the extra V1 cohort. Assume free C1 alone is labile."
    )
    c1: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=on * c1 * partial,
                    per_cycle=[move(1, partial, complete), spend(1, c1)])
    release = cycle(rate=off * complete,
                    per_cycle=[move(1, complete, partial), form(1, c1)])


c1 = cell.stock(cytosol, "free_atp6v1c1", U)
partial = cell.stock(cytosol, "endosomal_v1_without_c", U)
parts: tuple[Component, ...] = (
    C1Recruitment(c1=c1, partial=partial, complete=v1),
    Access(pool=c1).named("atp6v1c1_access"),
    Access(pool=v1).named("spare_v1_access"),
    # Supply now comes from translation of the MITF-M-driven message in
    # l09_mitf_atp6v1c1 (R-HSA-9858912, PMID 26092939), which owns it; the
    # former zero-rate input here is removed so there is one owner.
    degradation(c1, 0.1 / T, source="Assume 10 T free lifetime, five recruitment times at 1 U."),
)
start: dict[Stock, Quantity] = {c1: 0 * U, partial: 0 * U}

parts = (*parts, *shared_draws(partial))
