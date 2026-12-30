"""Extend CBLL1 after the sixth transfer. Compare remaining active
ligase and uptake of MDM2 cargo with and without completed-chain release.
Each new state retains two phosphotyrosines and six Ub on one CDH1.
Alpha, beta and p120 were already released upstream.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_cbll1 import active, stages
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_cdh1_tag import CadherinEntry, CadherinRelease, eps15
from runs.contributions.l09_serpinb13 import idle, loaded, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HakaiRelease(CadherinRelease):
    source = (
        "Q75N03 and R-HSA-9934753. Assume the completed chain permits "
        "dimer recycling before endocytosis, borrowing the MDM2 2 T "
        "residence. Earlier intermediates remain processive."
    )


class HakaiEntry(CadherinEntry):
    source = (
        "doi:10.1038/ncb758 epithelial cell evidence for Hakai-associated "
        "CDH1 uptake. PMID 15601859 distinguishes internalization from "
        "subsequent sorting. Assume access to the same EPS15 and dynamin "
        "machinery as MDM2 cargo at the same effective rate. Track only "
        "delivery, with no claim that ubiquitin is required for all uptake."
    )


surface = cell.stock(cytosol, "surface_2py_cdh1_ub6", U)
arrived = cell.stock(cytosol, "early_endosome_2py_cdh1_ub6", U)
parts: tuple[Component, ...] = (
    # l02_capn15_cdh1 cleaves the same ubiquitinated surface pool,
    # so it is allocated between uptake and proteolysis.
    Access(pool=surface).named("surface_ub6_cdh1_access"),
    HakaiRelease(complexed=stages[-1], ligase=active, pair=surface),
    HakaiEntry(surface=surface, adaptor=eps15, motor=loaded, recycled=idle,
               released=gdp, phosphate=phosphate_c, delivered=arrived),
)
start: dict[Stock, Quantity] = {surface: 0 * U, arrived: 0 * U}

parts = (*parts, *shared_draws(arrived))
