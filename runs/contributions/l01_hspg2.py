"""PMID 21996443, isolated LG3 interaction with integrin.
In an alpha2beta1-positive endothelial context compare collagen IV
capture at matched talin and varied BMP1 processing of perlecan.
Count the complex once in receptor, talin and released LG3 totals.
Keep the perlecan remainder separate from the fragment balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact, alpha2
from runs.contributions.l09_perlecan import lg3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LgThreeContact(MatrixContact):
    source = (
        "Assume released LG3 reaches the extracellular receptor face "
        "with permissive calcium and temporarily excludes collagen "
        "while preserving talin engagement. Borrow the collagen 1 T "
        "unit-input encounter and 2 T residence. No force assigned."
    )


bound = cell.stock(cytosol, "itga2_itgb1_talin_perlecan_lg3", U)
parts: tuple[Component, ...] = (LgThreeContact(receptor=alpha2, matrix=lg3, bound=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
