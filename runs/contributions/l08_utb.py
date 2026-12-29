"""SLC14A1 Q13336 RHEA:32799. PMC3774180 reports human colonic
UT-B and bidirectional urea flux in mucosa. Represent the basolateral
step alone. Compare recovery of an ARG1-derived urea pulse in the
shared bath and the resulting reduction in outward AQP9 drive if
both pores are supplied. Coexpression is a modeling choice. Bath plus
cytosol plus UT-A1 lumen counts the full pulse, no ion coupling.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_arg1 import urea
from runs.contributions.l08_aqp3 import GlycerolPore
from runs.contributions.l08_aqp9 import external
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UreaPore(GlycerolPore):
    source = (
        "Borrow the AQP9 dilute urea permeability scale 0.5/(U T) "
        "per conducting protomer. Assume equal effective volumes. "
        "Whole tissue flux does not identify individual pore rates."
    )


surface = cell.stock(cytosol, "basolateral_slc14a1_pores", U)
route = UreaPore(pore=surface, external=external, internal=urea)
parts: tuple[Component, ...] = (
    route, Access(pool=external).named("basolateral_urea_access"),
    synthesis(surface, 0 * U / T, source="Conditional epithelial surface delivery."),
    degradation(surface, 0.1 / T, source="Borrow 10 T AQP9 residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
