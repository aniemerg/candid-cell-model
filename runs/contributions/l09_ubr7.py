"""Q8N806. PMC6438984, H2B monoubiquitylation by UBR7 in vitro
and in human cells. doi:10.1038/s41419-024-07145-z supports UbcH6
association. Use the existing nuclear UBE2E1 pool and K120 sites.
Each engaged pair holds one UBR7, one E2 and one Ub, unavailable
to PRC1 until escape or transfer. ENY2 sees the same marked H2B.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_ube2e1 import WriterEngagement, charged, idle
from runs.contributions.l09_ube2a import site, marked
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ubr7Transfer(WriterEngagement):
    source = (
        "Borrow UbcH6 encounter 1/(U T), escape 0.5/T and transfer "
        "0.15/(U T) from PRC1. Assume exposed free histone sites "
        "can receive either UBR7 or PAF-mediated modification."
    )


active = cell.stock(nucleus, "active_ubr7", U)
bound = cell.stock(nucleus, "ubr7_ube2e1_ub", U)
parts: tuple[Component, ...] = (
    Ubr7Transfer(writer=active, charged=charged, occupied=bound, idle=idle,
                 substrate=site, marked=marked),
    Access(pool=site).named("h2bk120_access"),
    Access(pool=bound).named("ubr7_complex_access"),
    Access(pool=active).named("ubr7_access"),
    synthesis(active, 0 * U / T, source="Conditional nuclear UBR7 pulse."),
    degradation(active, 0.05 / T, source="Borrow RNF20-RNF40 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ubr7 = measured_lifetime("UBR7", active)
parts = life_ubr7.renew(parts)
start.update(life_ubr7.start)
