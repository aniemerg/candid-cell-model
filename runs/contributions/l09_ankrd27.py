"""Q96NW4. PMID 23104059 structure and SNARE assembly assays
support a nonfusogenic VARP-VAMP7 complex. Use endosomal VAMP7
after NSF reset. Count closed in both VAMP7 and VARP totals.
Only ready sites support the existing VPS41 LAMP2A and pigment
routes. Assume endosomal capture excludes the same VARP from early
RAB21 exchange by localization during residence. No claim of
allosteric inhibition of its GEF domain.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_agfg1 import ready
from runs.contributions.l11_varp import gef
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VarpClamp(InhibitorBinding):
    source = (
        "Assume one VARP per folded-back VAMP7, 1 T capture at unit "
        "partner to compete with carrier entry, 2 T residence before "
        "return to the ready pool. Bound VARP escapes free turnover."
    )


closed = cell.stock(cytosol, "varp_closed_vamp7", U)
parts: tuple[Component, ...] = (
    VarpClamp(inhibitor=gef, partner=ready, bound=closed),
    Access(pool=gef).named("varp_access"),
)
start: dict[Stock, Quantity] = {closed: 0 * U}
