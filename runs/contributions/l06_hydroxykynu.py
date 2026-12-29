"""Human-GEM 2.2.0 MAR04225 (CC BY 4.0), Q16719 RHEA:25144.
At equal KMO input compare xanthurenate and LAT2 exchange as KYNU
varies. The ten-carbon substrate splits into one seven-carbon
hydroxyanthranilate and one three-carbon alanine. No matrix input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_kynu import KynurenineCleavage, active, alanine
from runs.contributions.l06_kmo import hydroxy
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxykynurenineCleavage(KynurenineCleavage):
    source = (
        "doi:10.1111/j.1432-1033.1996.0460u.x. Use the l05_kynu "
        "illustrative 250-fold slope ratio for human enzyme with "
        "both substrates dilute, water and protons buffered. "
        "Reuse existing active PLP-loaded sites. Hepatocyte total "
        "copies (PMID 35579278) do not determine active U."
    )


product = cell.stock(cytosol, "3_hydroxyanthranilate", U)
route = HydroxykynurenineCleavage(active=active, kyn=hydroxy, alanine=alanine,
                                 anthranilate=product, slope=1 / (U * T))
parts: tuple[Component, ...] = (route, Access(pool=hydroxy).named("cytosolic_hydroxykynurenine_access"))
start: dict[Stock, Quantity] = {product: 0 * U}
