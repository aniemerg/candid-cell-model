"""Q9Y6M4 PMID 35487243. Resolve a membrane-competent CK1 gamma 3
cohort alongside the existing gamma 1 representation. Compare Axin
recruitment with the same primed input across gamma 3 amounts. Count
one kinase and receptor in each docked state, and one extra ATP to ADP
per receptor reaching the dual-mark pool. Retain the parallel route
because loss of gamma 3 activity need not eliminate the response.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_tmem198 as ck
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaThreeRecruitment(ck.MembraneRecruitment):
    source = (
        "PMID 35487243, cellular LRP6 phosphorylation response. "
        "Assign an effective second transfer after priming, with no "
        "direct site assignment. Borrow TMEM198 dependence, 2 T escape "
        "and unit-input 1/T turnover as assumptions for this isoform."
    )


active = cell.stock(cytosol, "surface_active_csnk1g3", U)
bound = cell.stock(cytosol, "wnt_lrp6_primed_csnk1g3", U)
parts: tuple[Component, ...] = (
    GammaThreeRecruitment(scaffold=ck.scaffold, primed=ck.primed, ck1=active, docked=bound,
                           double=ck.double, atp=ck.atp_c, adp=ck.adp_c),
    Access(pool=ck.primed).named("primed_lrp6_access"),
    synthesis(active, 0 * U / T, source="Optional resolved membrane gamma 3 input."),
    degradation(active, 0.1 / T, source="Borrow 10 T gamma 1 free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
