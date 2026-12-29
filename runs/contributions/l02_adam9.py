"""R-HSA-2168960. Add conditional ADAM9 to the ADAM10-only route.

PMC2749112 reports about 55% lower constitutive collagen XVII
shedding in mouse keratinocytes lacking ADAM9. Use the fraction
only as a relative activity prior in a two-sheddase comparison.
Do not infer absolute abundance, direct ADAM17 activity, or
quantitative transfer of the mouse result to human epidermis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_col17a1 import surface, stub, shed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConstitutiveShedding(Component):
    source = (
        "Scale l02_col17a1 trimer release hazard by 55/45 at equal "
        "unit protease stocks. Preserve three stubs per soluble "
        "ectodomain. Allow both unit demands under a 1/T limit. "
        "Buffer metals and water, omit serial cleavage intermediates."
    )
    enzyme: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter((55 / 45 / 3) / (U * T), nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(trimer, capacity=limit * trimer, grant=proportional)
    shed = cycle(rate=activity * enzyme * trimer,
                 per_cycle=[move(1, trimer, product), form(3, stub)], publish_extent=True)


active = cell.stock(cytosol, "surface_active_adam9", U)
route = ConstitutiveShedding(enzyme=active, trimer=surface, stub=stub, product=shed)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional processed surface ADAM9 pulse."),
    degradation(active, 0.05 / T, source="Assume ADAM10-like 20 T surface lifetime."),
)
# At fixed trimer delivery and ADAM10 vary ADAM9. Compare early
# laminin-332 sequestration and VII anchoring. Total stubs equal
# three times both shedding extents combined from intact-only input.
start: dict[Stock, Quantity] = {active: 0 * U}
