"""R-HSA-2537499. Denatured type I sets can withhold active MMP19.

JBC S0021925819804520 reports type I gelatin cleavage by the human
catalytic domain in vitro. Apply conditionally to secreted active
MMP19 in the nidogen route. Use only extracellular gelatin exposed
after collagen cleavage. Keep fibronectin-associated sets inaccessible
until released. Do not infer native type I cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gelatin_ii import GelatinIIProcessing
from runs.contributions.l02_mmp15 import gelatin, peptides
from runs.contributions.l09_mmp19 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MMP19Digestion(GelatinIIProcessing):
    source = (
        "Borrow MMP2/9 gelatin capture 1/(U T) and 1 T occupied "
        "processing to compare access at fixed enzyme. Assume "
        "buffered metals and water, no relative efficiency ranking."
    )


held = cell.stock(cytosol, "matrix_mmp19_type_i_gelatin", U)
parts: tuple[Component, ...] = (
    MMP19Digestion(free=active, substrate=gelatin, held=held, product=peptides, finish=1 / T),
)
# Compare nidogen cleavage and matrix gelatin capture at fixed
# MMP19. Count held as one enzyme and one type I fragment set.
start: dict[Stock, Quantity] = {held: 0 * U}
