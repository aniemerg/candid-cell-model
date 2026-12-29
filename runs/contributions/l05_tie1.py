"""P35590 RHEA:10596. PMC135589 supports a Tie1 Y1113-dependent
PI3K response using a chimeric receptor. Assume a stimulated surface
cohort with accessible kinase and one such docking site, leaving
native activation and Tie2 cross-regulation unspecified. Use effective
p85 recruitment without requiring stable direct binding. Count one
ATP per tail and one per PIP3. Compare free PI3K and TEK occupancy
at equal PIP2. Receptors remain in the three states over a short pulse.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_tek import Tie2Signal, mobile, pip2, pip3, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TieOneSignal(Tie2Signal):
    source = __doc__ + " Borrow TEK unit transfer times of 1 T and docking midpoint 0.25 U."


stimulated = cell.stock(cytosol, "active_surface_tie1", U)
marked = cell.stock(cytosol, "tie1_py1113", U)
bound = cell.stock(cytosol, "tie1_pi3k", U)
parts: tuple[Component, ...] = (
    TieOneSignal(stimulated=stimulated, phosphorylated=marked, mobile=mobile,
                 docked=bound, lipid=pip2, product=pip3, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {stimulated: 0 * U, marked: 0 * U, bound: 0 * U}
