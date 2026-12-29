"""Q5SVS4 RHEA:73207. PMID 31356773, purified human UCP6
reconstitution, sulfate Km 0.7 mM and Vmax 0.5 mmol/min/g.
Compare to UCP5 by borrowing the Vmax ratio at equal active
carrier mass per U. This ignores variation in reconstitution yield.
Select optional coexpression, without inferring tissue abundance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_ucp5 import sulfite, sulfate, ims_sulfite, ims_sulfate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxyanionExchange(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    sulfate_half = parameter(0.7 * U, nonnegative=True)
    sulfite_half = parameter(1.4 * U, nonnegative=True)
    turnover = parameter((0.5 / 4.7) / T, nonnegative=True)
    swap = cycle(
        rate=turnover * carrier * internal / (sulfite_half + internal)
             * counter / (sulfate_half + counter),
        per_cycle=[move(1, internal, exported), move(1, counter, imported)],
        publish_extent=True,
    )

 
active = cell.stock(matrix, "active_slc25a30", U)
# As for UCP5 use 1 mM/U sulfate and twice that half-response
# amount for sulfite. Neither Km directly establishes sided binding.
route = OxyanionExchange(
    carrier=active, internal=sulfite, exported=ims_sulfite,
    counter=ims_sulfate, imported=sulfate,
).named("ucp6_exchange")
parts: tuple[Component, ...] = (
    route,
    Access(pool=sulfite).named("matrix_sulfite_access"),
    Access(pool=ims_sulfate).named("ims_sulfate_access"),
    synthesis(active, 0 * U / T, source="Optional renal carrier cohort."),
    degradation(active, 0.05 / T, source="Match UCP5 illustrative 20 T lifetime."),
)
# At fixed ETHE1 output compare equal UCP6 and UCP5 pulses. The
# shared 2/T allocation ceiling exceeds their summed unit-input
# uptake. Both deliver one SUOX substrate per matrix sulfate gained.
start: dict[Stock, Quantity] = {active: 0 * U}
