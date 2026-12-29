"""MAR06646 RHEA:16178. Compare equal active-site amounts of
ALDH1A1 and ALDH1A2 at matched BCO1 retinal supply. Follow RAR
corepressor release and LDH redox input. Preserve a C20 retinoid
and convert one NAD+ to NADH for each aldehyde oxidized.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_aldh1a2 import RetinalOxidationA2
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinalOxidationA1(RetinalOxidationA2):
    source = (
        "P00352 PMC4306688 Table 2. Purified human ALDH1A1 apparent "
        "all-trans-retinal Km 285 nM at assumed 10 µM/U. Use matched "
        "A1:A2 catalytic rates 1.1:3.7 per minute to scale synthetic "
        "A2 maximum 1/T. Assume free aldehyde, inherited NAD+ midpoint "
        "0.048 U and buffered water and protons. Exclude cis substrates."
    )


active = cell.stock(cytosol, "active_aldh1a1", U)
route = RetinalOxidationA1(enzyme=active, aldehyde=retinal, acid=acid, nad=nad, nadh=nadh,
                           km=0.0285 * U, turnover=(1.1 / 3.7) / T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional ALDH1A1 expression pulse only."),
    degradation(active, 0.05 / T, source="Match ALDH1A2 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
