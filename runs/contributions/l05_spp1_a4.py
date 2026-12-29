"""R-HSA-2752118. Exp Cell Res 258 PII S0014482700949413
reports intact human osteopontin recognition by highly active
alpha4 beta1 in J6 cells. Assume this conformation for the supplied
talin-engaged cohort. Use 1 T unit-input binding and 2 T residence
as in JAM patch reinforcement, with bound SPP1 unavailable for
the first MMP cut. Compare osteocalcin retention and JAM occupancy
at equal intact SPP1. One talin and one osteopontin per contact."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l01_jam2 import engaged
from runs.contributions.l09_spp1 import intact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OsteopontinAlphaFour(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "spp1_itga4_itgb1_talin", U)
parts: tuple[Component, ...] = (
    OsteopontinAlphaFour(receptor=engaged, matrix=intact, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
