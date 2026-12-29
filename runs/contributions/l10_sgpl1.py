"""Compare PCYT2 demand for CTP and SGPP1 return across SK1
turnover. Each C18 sphingosine phosphate supplies a C2 phosphobase
and a C16 unsaturated aldehyde. Keep this distinct from hexadecanal
made from the saturated substrate in l12_sgpl1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_chkb import phosphoethanolamine
from runs.contributions.l09_sphingosine import s1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_sgpl1 import sgpl1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UnsaturatedSphingoidCleavage(Component):
    source = (
        "O95470 RHEA:33508, Human-GEM MAR00779. Use cytosol-facing "
        "PLP-loaded sites from l12_sgpl1. Borrow the saturated branch "
        "dilute coefficient 1/(U T) for sphingosine 1-phosphate, "
        "assuming low occupancy and no downstream aldehyde clearance."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    split = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[move(1, substrate, head), form(1, aldehyde)], publish_extent=True,
    )


aldehyde = cell.stock(cytosol, "trans_2_hexadecenal", U)
route = UnsaturatedSphingoidCleavage(enzyme=sgpl1, substrate=s1p, head=phosphoethanolamine, aldehyde=aldehyde)
parts: tuple[Component, ...] = (route, Access(pool=s1p).named("cytosolic_s1p_access"))
start: dict[Stock, Quantity] = {aldehyde: 0 * U}
