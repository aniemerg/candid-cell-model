"""P43251 RHEA:77171, PMID 9099842. Assume extracellular
biotinidase accessible in the apical bath of l08_smvt. Select
a biotin-only pulse without lipoate and pantothenate. Q9Y289
PMIDs 10329687 and 20980265 motivate two Na per substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_hlcs_acc2 import biotin
from runs.contributions.l08_smvt import carrier, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BiotinSalvage(Component):
    source = (
        "Use outside labels for extracellular amounts and buffer "
        "water. Assume one T mean cleavage at unit BTD. Borrow "
        "SMVT Na midpoint of 3 U and turnover of 1/T. Choose 1 U "
        "biotin midpoint without extrapolating retinal kinetics. "
        "Use only below mixed-cargo saturation."
    )
    hydrolase: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    outside_na: Stock = reads_amount(U)
    inside_na: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _sodium = outside_na / (3 * U + outside_na)
    split = cycle(
        rate=activity * hydrolase * conjugate,
        per_cycle=[move(1, conjugate, vitamin), form(1, lysine)], publish_extent=True,
    )
    enter = cycle(
        rate=turnover * transporter * _sodium * _sodium * vitamin / (1 * U + vitamin),
        per_cycle=[move(1, vitamin, internal), move(2, outside_na, inside_na)], publish_extent=True,
    )


active, conjugate, lysine, outside = (
    cell.stock(cytosol, name, U) for name in (
        "outside_active_btd", "outside_biocytin", "outside_lysine", "outside_biotin",
    )
)
route = BiotinSalvage(hydrolase=active, conjugate=conjugate, lysine=lysine,
                       vitamin=outside, transporter=carrier, internal=biotin,
                       outside_na=sodium_out, inside_na=sodium_in)
parts: tuple[Component, ...] = (
    route, degradation(active, 0.1 / T, source="Assume 10 T bath residence in closed supply pulse."),
)
# At equal SMVT and biocytin compare Na/K pump input as BTD varies.
# One lysine remains outside per liberated vitamin. No direct matrix entry.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, conjugate, lysine, outside)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_btd_active_access"),
)
