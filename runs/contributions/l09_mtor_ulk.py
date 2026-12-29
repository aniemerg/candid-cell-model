"""R-HSA-5672817, Hosokawa et al. PMID 19211835, nutrient-dependent
association in mammalian cells. Reuse the cytosolic face of the
lysosome from l06_gator. Count one complex of each kind per pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gator import active
from runs.contributions.l09_ulk import resting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RaptorDocking(Component):
    source = (
        "Assume RAPTOR docking blocks AMPK access to resting ULK1 "
        "and the message-opening activity of occupied mTORC1 "
        "(substrate competition motivated by PMID 21460630). "
        "Borrow the 2/(U T) engagement and 0.5/T release scales "
        "of l06_gator message regulation."
    )
    surface: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * surface * substrate,
                 per_cycle=[spend(1, surface), spend(1, substrate), form(1, pair)])
    release = cycle(rate=dissociation * pair,
                    per_cycle=[spend(1, pair), form(1, surface), form(1, substrate)])


pair = cell.stock(cytosol, "surface_mtorc1_ulk1_complex", U)
parts: tuple[Component, ...] = (
    RaptorDocking(surface=active, substrate=resting, pair=pair),
    Access(pool=active).named("surface_mtorc1_access"),
    Access(pool=resting).named("resting_ulk1_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
