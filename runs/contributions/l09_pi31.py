"""R-HSA-9908844. PMC10319324 mammalian cryo-EM and inhibition
assays favor two PI31 monomers per inhibited core. Select the
fully engaged limit. Assume exclusion of both PA28 and 19S capture
while occupied, with no stripping of pre-existing caps. This
optional pool does not estimate basal inhibition in intact cells.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_psmg3 import core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pi31Occupancy(Component):
    source = (
        "Lump two captures in the dilute limit, assuming 1/T "
        "occupation at 1 U free inhibitor and 2 T mean residence "
        "as for PA28. Reuse uncapped core access from l09_pa28."
    )
    inhibitor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * inhibitor * inhibitor * available,
                 per_cycle=[move(1, available, held), spend(2, inhibitor)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, available), form(2, inhibitor)])


inhibitor = cell.stock(cytosol, "free_psmf1", U)
held = cell.stock(cytosol, "psmf1_pair_20s", U)
parts: tuple[Component, ...] = (
    Pi31Occupancy(inhibitor=inhibitor, available=core, held=held),
    Access(pool=inhibitor).named("pi31_access"),
    synthesis(inhibitor, 0 * U / T, source="Conditional PI31 monomer pulse."),
    degradation(inhibitor, 0.1 / T, source="Borrow 10 T free PAC lifetime."),
)
start: dict[Stock, Quantity] = {inhibitor: 0 * U, held: 0 * U}
