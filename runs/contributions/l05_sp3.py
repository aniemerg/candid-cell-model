"""Q02447. PMC85165 reports SP3 binding at the human cyclin D1
Sp1-like site in nuclear extracts. Assume exclusive, reversible
binding of DNA-competent SP3 on the same acetylated sites as Sp1.
Use only the binding result, without assigning a direct transcriptional
sign to SP3 or modeling changes to its SUMO state.

Compare matched positive CCND1 footprints and limiting Sp1 with and
without SP3. Follow redistributed Sp1 through l07_sp1 at competent
CDH1 promoters into RNA export. Overlap of these responses is a
hypothesis. Count each bound footprint once in both SP3 and H3ac
inventory. Keep total promoter equivalents fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount, spend
from runs.contributions import l09_taf1 as sites
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinSp3(Component):
    source = "Assume equal Sp1 and SP3 rates of 1/(U T) capture and 0.5/T release."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    recruit = cycle(rate=sites.route.binding * free * vacant,
                    per_cycle=[move(1, vacant, bound), spend(1, free)], publish_extent=True)
    detach = cycle(rate=sites.route.release * bound, per_cycle=[move(1, bound, vacant), form(1, free)])


free = cell.stock(nucleus, "available_sp3", U)
bound = cell.stock(nucleus, "ccnd1_promoter_h3ac_sp3", U)
parts: tuple[Component, ...] = (
    CyclinSp3(free=free, vacant=sites.marked, bound=bound),
    Access(pool=sites.marked).named("ccnd1_h3ac_access"),
    Access(pool=free).named("sp3_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear SP3 supply."),
    degradation(free, 0.05 / T, source="Borrow TAF1 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
