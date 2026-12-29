"""R-HSA-216076 PMID 7525578 distinguishes full-length alphaV
beta8 binding to immobilized vitronectin from stable adhesion.
Assume a preassembled surface pulse without talin or internalization.
Borrow the beta3 1 T unit association and 2 T residence solely for
occupancy. Compare beta5 uptake and PAI-1 binding with matched VTN.
Each bound receptor retains one matrix opportunity."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_vtn import vtn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaEightRecognition(MatrixContact):
    source = __doc__


receptor = cell.stock(cytosol, "surface_itgav_itgb8", U)
held = cell.stock(cytosol, "vtn_itgav_itgb8", U)
parts: tuple[Component, ...] = (
    BetaEightRecognition(receptor=receptor, matrix=vtn, bound=held),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, held: 0 * U}
