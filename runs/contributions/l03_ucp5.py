"""O95258 RHEA:73207. PMID 31356773 reconstituted human UCP5,
sulfate Km 1.2 mM and Vmax 4.7 mmol/min/g. Borrow counterexchange
over weak uniport. Choose an initial matrix sulfite load with
available IMS sulfate. Ignore other substrates, proton conductance
and reverse flow during this interval. Keep IMS and matrix distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gphn import sulfite as ims_sulfite, sulfate as ims_sulfate
from runs.contributions.l03_ethe1 import sulfite
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OxyanionExchange(Component):
    source = (
        "For sensitivity use 1 mM/U accessible sulfate. Use the "
        "measured sulfate half point on the IMS side by analogy and "
        "assume weaker sulfite affinity, twice the sulfate midpoint. "
        "No protein mass calibration. Match ETHE1 maximum 1/T per "
        "carrier. One divalent anion passes each way."
    )
    carrier: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    sulfate_half = parameter(1.2 * U, nonnegative=True)
    sulfite_half = parameter(2.4 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    swap = cycle(
        rate=turnover * carrier * internal / (sulfite_half + internal)
             * counter / (sulfate_half + counter),
        per_cycle=[move(1, internal, exported), move(1, counter, imported)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a14", U)
sulfate = cell.stock(matrix, "sulfate", U)
route = OxyanionExchange(carrier=active, internal=sulfite, exported=ims_sulfite,
                          counter=ims_sulfate, imported=sulfate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balanced unit inner membrane supply."),
    degradation(active, 0.05 / T, source="Borrow ETHE1 20 T lifetime."),
)
# At fixed ETHE1 and oxidized SUOX inputs vary initial IMS sulfate.
# Without counter-substrate no transport occurs. SUOX can replenish it.
# Each transfer conserves each oxyanion across the membrane.
start: dict[Stock, Quantity] = {active: 1 * U, sulfate: 0 * U}
