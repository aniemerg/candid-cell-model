"""At low free retinal, more ALDH1A2 competes with RDH11 and supplies
the same all-trans-retinoate that promotes RAR corepressor exchange.
Each retinoid retains its carbon skeleton and each oxidized molecule
reduces one NAD+. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinalOxidationA2(Component):
    source = (
        "O94788 RHEA:16177. Purified human ALDH1A2, PMC4306688 "
        "Table 2, all-trans-retinal Km 56 nM at local 10 micromolar/U. "
        "The same study reports 261 nM for ALDH1A3, unlike its model "
        "source. Avoid inferring an intrinsic isoform ranking across "
        "assays. Borrow ALDH1A3 NAD+ midpoint and synthetic maximum "
        "1/T without converting isolated kcat 3.7/min."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.0056 * U, within=(0.0001, 1000))
    oxidize = cycle(
        rate=turnover * enzyme * aldehyde / (km + aldehyde) * nad / (0.048 * U + nad),
        per_cycle=[move(1, aldehyde, acid), move(1, nad, nadh)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldh1a2", U)
route = RetinalOxidationA2(enzyme=active, aldehyde=retinal, acid=acid, nad=nad, nadh=nadh)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional free-retinal oxidation pulse."),
    degradation(active, 0.05 / T, source="Assume 20 T persistence beyond pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
