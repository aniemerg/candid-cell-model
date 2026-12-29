"""Compare alphaVbeta5 uptake and alphaVbeta3 adhesion at equal
vitronectin, talin and SDC1. Keep talin on the beta3 cohort through
both syndecan capture and handoff. Count one syndecan per pair.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_vtn import engaged, vtn, adhesion
from runs.contributions.l06_sdc1_avb5 import SyndecanAssistance, surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaThreeAssistance(SyndecanAssistance):
    source = (
        "Reactome 99 R-HSA-2731123 SDC1:alphaVbeta3. Select talin-"
        "engaged beta3, with permissive coreceptors. Assume equal "
        "1/(U T) priming, 2 T residence and 2/(U T) vitronectin "
        "handoff as for beta5. Treat the extra capture efficiency "
        "as an illustrative sensitivity parameter."
    )


pair = cell.stock(cytosol, "sdc1_avb3_talin", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("sdc1_avb3_access"),
    BetaThreeAssistance(receptor=engaged, core=surface, pair=pair, ligand=vtn, engaged=adhesion),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
