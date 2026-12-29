"""Q9UQ90 RHEA:13065, PMC2754935. Treat human SPG7 with AFG3L2
as an additional mature mixed m-AAA hexamer cohort, distinct from
AFG3L2 homohexamers. Extrapolate mammalian MrpL32 processing
(Nolden et al., Cell 2005) to these sites. No fixed subunit ratio.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_afg3l2 as homo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MixedProcessing(Component):
    source = (
        "Match homohexamer unit-input 1/T cleavage, 1 U ATP midpoint "
        "and one minimum ATP cost per processed L32. Buffer water and "
        "protons. Both proteases supply the same LSU incorporation step."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    process = cycle(
        rate=cleavage * enzyme * precursor * atp / (1 * U + atp),
        per_cycle=[spend(1, precursor), spend(1, atp), form(1, product), form(1, leader),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(matrix, "mixed_spg7_afg3l2_hexamer", U)
route = MixedProcessing(enzyme=active, precursor=homo.precursor, product=homo.mature,
                        leader=homo.leader, atp=homo.atp_m, adp=homo.adp_m, pi=homo.phosphate)
# Mathieson PMID 29449567 Data 2 row 4566. Use mean of 57.37 and
# 60.973 h nondividing hepatocyte SPG7 half-lives as a proxy for
# mixed particle loss, borrowing l03_afg3l2 local 10 min/T mapping.
loss = 0.693147 / (59.1715 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=homo.precursor).named("pre_mrpl32_access"),
    synthesis(active, loss * (0.5 * U), source="Assume half-unit mixed cohort maintenance."),
    degradation(active, loss, source="Hepatocyte SPG7 proxy above."),
)
# Hold pre-L32 fixed. Sum both processing extents for released leaders.
start: dict[Stock, Quantity] = {active: 0.5 * U}
