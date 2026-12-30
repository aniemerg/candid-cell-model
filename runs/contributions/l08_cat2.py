"""P52569-1, L-arginine transport through plasma membrane CAT2B.

PMID 9174363 compares human CAT-2B with higher-affinity CAT-1.
Use the supplied 0.32 mM L-arginine Km as 3.2 U at 0.1 mM/U. Keep
the same maximum throughput per carrier as CAT-1 to isolate affinity.
Ignore differential trans-stimulation in this net transport approximation.
Compare RARS1 charging at equal total carrier, shifting capacity from
CAT-1 to CAT-2B. Bath depletion is summed net transport of both.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_cat1 import bath, cat_flux
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArginineBathAccess(Component):
    source = "Assume two bath equivalents per T available to competing carriers."
    outside: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(outside, capacity=ceiling * outside, grant=proportional)


surface = cell.stock(cytosol, "active_surface_cat2b", U)
route = cat_flux(3.2 * U, "cat2bflux", surface, bath)
supply = synthesis(surface, 0 * U / T, source="Supply optional CAT2B surface pulse.")
loss = degradation(surface, 0.1 / T, source="Match CAT1 illustrative active lifetime.")
parts: tuple[Component, ...] = (ArginineBathAccess(outside=bath), route, supply, loss)
start: dict[Stock, Quantity] = {surface: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=surface).named("bl_l08_cat2_surface_access"),
)
