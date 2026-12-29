"""Q9UI32 RHEA:15889. PMC8130709 human recombinant GLS2
supports a cooperative glutamine response in an appropriate
protein and phosphate regime. Select assembled hepatic sites
by supplying GLS2 message. No renal KGA expression required.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_gls as renal, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HepaticGlutaminase(Component):
    source = (
        "Illustrative Hill slope two and 4 U midpoint, about twice "
        "the KGA scale at 1 mM/U. Use half the KGA turnover and "
        "borrow its permissive phosphate factor for comparison. "
        "Assume rapid oligomer assembly after import. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(4 * U, nonnegative=True)
    _occupied = substrate * substrate / (half * half + substrate * substrate)
    _phosphate = (0.1 * U + pi) / (1 * U + pi)
    hydrolyze = cycle(
        rate=turnover * enzyme * _occupied * _phosphate,
        per_cycle=[spend(1, substrate), form(1, amino), form(1, nitrogen)], publish_extent=True,
    )


message = cell.stock(cytosol, "gls2_mrna", U)
engaged = cell.stock(cytosol, "gls2_ribosomes", U)
active = cell.stock(matrix, "active_gls2_sites", U)
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=active).named("translate_gls2")
route = HepaticGlutaminase(enzyme=active, substrate=renal.glutamine, pi=renal.phosphate,
                          amino=renal.glutamate, nitrogen=renal.ammonium)
parts: tuple[Component, ...] = (
    production, route, Access(pool=renal.glutamine).named("matrix_glutamine_access"),
    degradation(active, 0.05 / T, source="Borrow KGA synthetic 20 T lifetime."),
)
# At equal CPS1 delivery vary GLS2 message. Each glutamine contributes
# one ammonium and one glutamate, also available for NAGS.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, active: 0 * U}
