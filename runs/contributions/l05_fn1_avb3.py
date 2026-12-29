"""R-HSA-216050 PMID 1707824 supports alphaVbeta3 adhesion
to fibronectin in microvascular endothelial cells. Select this
alternative alongside existing alphaVbeta6. Assume the same exposed
FN site is unavailable to either receptor during occupancy and
one talin remains attached. Match the tenascin unit association of
1/(U T) and 2 T residence. Compare tenascin masking and integrin
retention as TGM2 converts soluble FN to matrix sites. Count each
new adhesion once in the FN site, talin and receptor inventories.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibronectinBetaThree(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "matrix_fn1_itgav_itgb3_talin", U)
parts: tuple[Component, ...] = (
    FibronectinBetaThree(receptor=engaged, matrix=vacant, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
