"""Compare route.activity at zero and 0.05/(U² T) with plain
endosomal PI and a small PI3P patch input. Follow PIP4K2C access
and SPG11 recruitment. Each direct event retains one inositol
backbone and transfers one ATP phosphate. Indirect PI5P from
PI(3,5)P2 still requires phosphatase activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import plain, five, patch, atp_c, adp_c
from runs.contributions.l09_fig4 import assembled
from runs.contributions.l09_turnover import Access


class DirectFiveKinase(Component):
    source = (
        "R-HSA-1675866 PMIDs 10419465 and 12270933 direct PI "
        "phosphorylation hypothesis. PIKfyve is the kinase of the "
        "1:5:1 PIKfyve-VAC14-FIG4 complex, FIG4 the phosphatase. "
        "PMID 33098764 steric restriction of assembled kinase and "
        "PMC3491506 indirect PI5P predominance motivate leaving "
        "direct transfer off by default. For sensitivity assume a "
        "permissive conformer with 5% of the l03_mtmr6 free kinase "
        "unit rate, rapid PI3P-dependent membrane access at assumed "
        "1 U midpoint. Existing l09_fig4 assembly and free turnover "
        "remain unchanged. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * substrate * donor * site / (site + 1 * U),
                     per_cycle=[move(1, substrate, product), move(1, donor, released)],
                     publish_extent=True)


route = DirectFiveKinase(enzyme=assembled, site=patch, substrate=plain, product=five,
                         donor=atp_c, released=adp_c)
parts: tuple[Component, ...] = (route, Access(pool=plain).named("late_endosomal_pi_access"))
start: dict[Stock, Quantity] = {}
