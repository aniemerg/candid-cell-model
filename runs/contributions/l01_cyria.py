"""At fixed RAC1 exchange compare WAVE and PAK3 recruitment.

Each occupied CYRI-A unit holds one RAC1 with GTP still present.
Return intact active RAC1 to the common pool for hydrolysis.
This short residence approximation omits resetting during capture.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyriAContact(SkaPairing):
    source = (
        "Q9H0Q0 doi:10.1083/jcb.202012114 Fig 2 CYRI-A:active RAC1 "
        "and PMID 30250061 WAVE antagonism. Use a 1:1 encounter with "
        "prelocalized CYRI-A, excluding simultaneous effector binding. "
        "Assume 1/(U T) capture and 0.5/T escape without converting "
        "in vitro affinity to model units."
    )


free = cell.stock(cytosol, "membrane_cyria", U)
held = cell.stock(cytosol, "cyria_rac1_gtp", U)
parts: tuple[Component, ...] = (CyriAContact(first=free, second=rac, pair=held),)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
