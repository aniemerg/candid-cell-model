"""Q8N465 RHEA:38295, matrix D-2-hydroxyglutarate oxidation.

PMID 31349060 establishes direct reduction of recombinant human ETF.
Use two one-electron ETF transfers as in l10_etf. ADHFE1 and this
reaction together recycle one C5 skeleton per completion. ETFDH
passes the electron pair to the respiratory quinone pool. The L form
and ordinary L-malate remain separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_adhfe1 import reduced
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyglutarateReturn(Component):
    source = (
        "PMID 33431826 apparent Km 0.12 mM D-2HG, distinct from "
        "0.17 mM D-malate. Assume 1 mM/U and bound FAD. Lump electron "
        "transfers with 2 U ETF midpoint equal to initial availability. "
        "Assume 1/T maximal turnover to compete on the MCAD timescale."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    etf: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * substrate / (0.12 * U + substrate) * etf / (2 * U + etf),
        per_cycle=[spend(1, substrate), spend(2, etf), form(1, product), form(2, radical)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_d2hgdh", U)
route = HydroxyglutarateReturn(enzyme=active, substrate=reduced, product=alpha_ketoglutarate,
                               etf=oxidized, radical=radical)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balance 1 U imported FAD-loaded enzyme."),
    degradation(active, 0.05 / T, source="Borrow ADHFE1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_d2hgdh_active_access"),
)
