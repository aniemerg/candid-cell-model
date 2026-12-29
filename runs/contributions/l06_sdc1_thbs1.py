"""Vary extracellular THBS1 patches at fixed collagen and SDC1.
Follow remaining syndecan for collagen retention and FGF2 presentation.
Use the matrix patch independently of the optional platelet integrin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc1 import InterstitialHSContact, surface
from runs.contributions.l05_itga2b import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThrombospondinRetention(InterstitialHSContact):
    source = (
        "Reactome 99 R-HSA-2681675 SDC1:THBS1. Select one accessible "
        "heparan-sulfate-bearing syndecan per matrix contact opportunity "
        "as in l05_itga2b, with no trimer stoichiometry inferred. Assume "
        "1/(U T) capture and 2 T residence as for SDC1 on collagen. "
        "Release before endocytosis."
    )


bound = cell.stock(cytosol, "sdc1_thbs1_patch", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("matrix_thbs1_access"),
    ThrombospondinRetention(receptor=surface, matrix=site, bound=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
