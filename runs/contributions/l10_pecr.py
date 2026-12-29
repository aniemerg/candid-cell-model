"""At fixed C16 trans-2 input compare hydration with and without PECR.
Each reduction preserves the acyl-CoA and NADP(H) totals. ACOX1 can
reoxidize returned acyl-CoA, potentially consuming NADPH and oxygen
while generating peroxide without shortening the chain. This tests a
shared-pool hypothesis, not evidence for physiological cycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_decr2 import nadph, nadp
from runs.contributions.l05_catalase import acyl, enoyl, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalEnoylReduction(Component):
    source = (
        "Q9BY49 RHEA:33763. PMID 10811639 reports mammalian NADPH "
        "specificity and C6-C16 activity, greatest at C10. Restrict "
        "this pulse to compatible chains. Borrow DECR2 unit-stock "
        "rate and assume buffered protons. No mapping of hepatocyte "
        "half-life in hours (PMID 29449567) to T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)],
                   publish_extent=True)


active = cell.stock(peroxisome, "active_pecr", U)
route = PeroxisomalEnoylReduction(enzyme=active, substrate=enoyl, product=acyl,
                                  donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=enoyl).named("peroxisomal_enoyl_access"),
    synthesis(active, 0 * U / T, source="Optional PECR cohort for compatible acyl chains."),
    degradation(active, 0.05 / T, source="Borrow illustrative DECR2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
