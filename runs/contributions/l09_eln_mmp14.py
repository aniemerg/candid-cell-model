"""R-HSA-2514790. Select MT1-MMP per event description and
PMID 19010778 (mouse macrophage elastolysis, MMP2-independent
component). Extrapolate dependence to a macrophage-like human
surface with optional MMP14 input. The catalyst listing for TMPRSS6
does not support assigning it this activity.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l09_eln_mmp12 import ElastinTurnover, displaced, site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceElastolysis(ElastinTurnover):
    source = (
        "Model one free surface enzyme equivalent engaged per accessible "
        "elastic patch. Effective occupancy includes possible indirect "
        "processing. No assertion of direct monomer sufficiency. Borrow "
        "MMP12 capture 1/(U T), processing 0.2/T and release of FBLN5. "
        "Bound patches withhold monomer from collagenase assembly."
    )


held = cell.stock(cytosol, "surface_mmp14_eln_fbln5", U)
fragments = cell.stock(cytosol, "surface_mmp14_eln_fragment_sets", U)
parts: tuple[Component, ...] = (
    SurfaceElastolysis(enzyme=monomer, substrate=site, bound=held,
                       residual=fragments, released=displaced),
)
start: dict[Stock, Quantity] = {held: 0 * U, fragments: 0 * U}
