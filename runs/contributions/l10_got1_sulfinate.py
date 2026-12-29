"""MAR03861 RHEA:70296. Compare CSAD output and LDH substrate
at matched CDO1 supply with and without GOT1 sulfinate transfer.
One C3 carbon skeleton passes to pyruvate with one sulfur released
to the cytosolic TSTD1 product pool. AKG accepts one amino group.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_csad import substrate
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l03_got2_sulfinate import MatrixSulfinate
from runs.contributions.l06_tstd1 import sulfite
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_got1 import active
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicSulfinate(MatrixSulfinate):
    source = (
        "PMC7711302 recombinant human GOT1 at 37 C, pH 8, 20 mM AKG. "
        "Use reported 28-fold efficiency preference for Asp to scale "
        "l10_got1 forward 0.147/(U² T). Local mass action approximation "
        "omits sigmoidal response (CSA K' 15.9 mM) and site saturation. "
        "Borrow matrix spontaneous breakdown lifetime 0.5 T, with "
        "buffered protons. All stocks here are cytosolic."
    )


intermediate = cell.stock(cytosol, "sulfinylpyruvate", U)
route = CytosolicSulfinate(enzyme=active, amino=substrate, keto=intermediate, acceptor=keto,
                           glutamate=glutamate, pyruvate=pyruvate, sulfite=sulfite,
                           k=(0.147 / 28) / (U * U * T))
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {intermediate: 0 * U}
