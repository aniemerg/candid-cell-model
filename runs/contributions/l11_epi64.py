"""Vary EPI64 during a PIP3 and ARAP2 pulse.

Compare ARAP2 phosphate release and remaining GTP-bound ARF6, adding
bound to free active before comparing. Bound retains one EPI64 and one
ARF6-GTP. GDP-bound ARF6 remains mobile. No second ARF6 GAP is implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Epi64Binding(Component):
    source = (
        "R-HSA-8854293. PMC3279397 places EPI64 with active Arf6 in "
        "epithelial trafficking. Test complete shielding from ARAP2 as "
        "a limiting case. Omit separate RabGAP chemistry. Assume reversible "
        "one-to-one binding, a 2 T residence and 1 T binding at unit "
        "partner as in ARAP2 docking. Budget two unit hazards per T."
    )
    free: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    arf_access = share(arf, capacity=ceiling * arf, grant=proportional)
    free_access = share(free, capacity=ceiling * free, grant=proportional)
    bind = cycle(rate=association * free * arf,
                 per_cycle=[move(1, arf, bound), spend(1, free)], publish_extent=True)
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, arf), form(1, free)])


free = cell.stock(cytosol, "available_epi64", U)
bound = cell.stock(cytosol, "surface_epi64_arf6_gtp", U)
route = Epi64Binding(free=free, arf=active, bound=bound)
supply = synthesis(free, 0 * U / T, source="Optional EPI64 pulse without continuing synthesis.")
loss = degradation(free, 0.1 / T, source="Borrow 10 T free lifetime from ARAP2.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
