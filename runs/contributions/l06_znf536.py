"""O15090. At matched RARalpha-RXRalpha and retinoid permissiveness
vary nuclear ZNF536 and compare RARB2 promoter occupancy, induced
RARB2 RNA and the message that l07_rarb takes to translation.
ZNF536 sits on the retinoic acid response element and keeps the
receptor off it. The defined transcript is RARB2: ZNF536 lowers how
much is made. Nothing is assigned to its maturation, export or
turnover, which stay with their owners. One ZNF536 per occupied
element, returned intact on release. Neural progenitor context,
conditional on the ZNF536 supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_nkx28 as sites
from runs.contributions.l04_rxra import vacant
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ElementOccupancy(sites.PromoterBinding):
    source = (
        "PMID 19398580 (Qin 2009, cultured cells and binding assays) "
        "ZNF536 binds retinoic acid response elements, interrupts "
        "RARalpha binding there, lowers retinoid-induced "
        "transcription and holds back neuronal differentiation. No "
        "affinity is reported. Assumed: the RARB2 element stands for "
        "the tandem AGGTCA class, and ZNF536 uses the same open "
        "chromatin gating, 1/(U T) association and 2 T residence as "
        "the receptor in l04_rxra, as an equal-rate competitor. An "
        "element holding ZNF536 recruits no p300 and makes no RNA."
    )


# Owned here: nuclear ZNF536 and the element it occupies. The vacant
# element keeps its owner (l04_rxra) and its one policy (rarb2_access_3
# in l07_rarb).
znf536 = cell.stock(nucleus, "nuclear_znf536", U)
blocked = cell.stock(nucleus, "rarb2_znf536", U)
parts: tuple[Component, ...] = (
    ElementOccupancy(free=znf536, vacant=vacant, bound=blocked, opened=ac.opened,
                     closed=ac.closed).named("l06_znf536_rare_occupancy"),
    Access(pool=znf536).named("l06_znf536_free_access"),
    synthesis(znf536, 0 * U / T, source="Optional neural ZNF536 supply. No Translation makes it yet."),
    degradation(znf536, 0.1 / T, source="Assume 10 T free nuclear lifetime. DNA-bound form protected."),
)
start: dict[Stock, Quantity] = {znf536: 0 * U, blocked: 0 * U}
