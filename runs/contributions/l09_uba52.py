"""R-HSA-8853514. PMID 26235645 supports post-translational
processing of mammalian UBA52. Use the same two cytoplasmic
hydrolases as for UBA80, with matched illustrative kinetics.
One eL40 and one Ub in each free or occupied precursor. No
instant ribosome assembly from the released protein.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_rps27a import Uba80Capture, Uba80Cleavage, usp9x, active, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


fusion = cell.stock(cytosol, "uba52_ub_el40_precursor", U)
bound = cell.stock(cytosol, "usp9x_uba52", U)
el40 = cell.stock(cytosol, "released_el40", U)
parts: tuple[Component, ...] = (
    Uba80Capture(enzyme=usp9x, client=fusion, bound=bound,
                 receptor=el40, ub=ubiquitin).named("usp9x_uba52_processing"),
    Uba80Cleavage(enzyme=active, adduct=fusion, peptide=el40,
                  free=ubiquitin).named("uchl3_uba52_processing"),
    Access(pool=fusion).named("uba52_access"),
)
start: dict[Stock, Quantity] = {fusion: 0 * U, bound: 0 * U, el40: 0 * U}
