"""Select the surface branch of RNF130-dependent LDLR sorting.

Q86XS8. PMC10065965 reports receptor ubiquitination and reduced
surface availability. The location of the decisive transfer is
unresolved. Choose free plasma membrane LDLR as a conditional
substrate and leave Commander-dependent recycling unchanged.
Compare PCSK9 commitment and MYLIP extension at equal receptor,
charged donor and ligand input. No destruction inferred at entry.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_mylip as idol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RNF130Sorting(idol.IdolSorting):
    source = (
        "Borrow UBE2D, two successive 1 T unit transfers and 1 T "
        "sorting from MYLIP as a replaceable proxy. Retain the "
        "distinct RNF130 cohort until endosomal commitment. No "
        "inference of linkage or obligate E2 specificity."
    )


active = cell.stock(cytosol, "surface_active_rnf130", U)
first = cell.stock(cytosol, "surface_rnf130_ldlr_ub", U)
extended = cell.stock(cytosol, "surface_rnf130_ldlr_ub2", U)
route = RNF130Sorting(enzyme=active, donor=idol.charged, spent=idol.e2, receptor=idol.surface,
                       first=first, extended=extended, committed=idol.committed)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional membrane-localized pulse as for MYLIP."),
    degradation(active, 0.1 / T, source="Borrow 10 T MYLIP lifetime."),
)
# First carries one Ub. Extended and shared committed each carry two.
start: dict[Stock, Quantity] = {active: 0 * U, first: 0 * U, extended: 0 * U}
