"""R-HSA-2467436. PMID 9367446 implicates alphaVbeta1 in
adhesion to immobilized agrin. Select the existing laminin-211
anchored Z+ cohort. In an optional muscle adhesion comparison
assume one accessible patch and no simultaneous LRP4 capture
during residence. Borrow DPP 1/(U T) association and 2 T dwell.
Use the existing receptor supply without requiring DPP expression.
Count one laminin, agrin, receptor and talin per contact. Compare
MuSK occupancy with matched matrix input and varied integrin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_dspp import engaged
from runs.contributions.l02_agrn_laminin import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AgrinIntegrin(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "laminin211_agrn_itgav_itgb1_talin", U)
parts: tuple[Component, ...] = (
    AgrinIntegrin(receptor=engaged, matrix=anchored, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
