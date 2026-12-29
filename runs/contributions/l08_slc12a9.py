"""An acid-trapped ammonium pulse and a shared chloride inventory.

Q9BXP2, lysosomal membrane EXP row 660507. PMID 39476838 reports luminal
ammonium and chloride accumulation on SLC12A9 loss and chloride-dependent
ammonium transport. Select NH4+ for this pulse rather than assigning K+
from phylogeny alone (row 844522). Assume electroneutral 1:1 outward
transfer while the luminal concentrations favor it. No fixed volume,
measured coupling ratio or reverse flux established for this model.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow,
)
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_slc4a11 import conductance
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AmmoniumExit(Component):
    source = (
        "PMID 39476838. Assume independent occupancy by both substrates with "
        "half saturation at 1 U, as in l06_slc6a14. At unit stocks the initial "
        "flux is 0.25 U/T. The pulse starts already protonated and paired "
        "with chloride, so there is no new draw on free luminal protons."
    )
    carrier: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    export = cycle(
        rate=turnover * carrier * trapped / (trapped + 1 * U) * chloride / (chloride + 1 * U),
        per_cycle=[move(1, trapped, released), move(1, chloride, cytosolic)],
        publish_extent=True,
    )


class AmmoniaSensitivity(Component):
    source = (
        "PMC6604051 supports NH3-sensitive uncoupling. Assume cytosolic NHx "
        "equilibrates rapidly at fixed pH and raises matrix NH3 availability. "
        "Use released equivalents as a proxy only. Hypothesize at most a "
        "doubling over basal conductance, half of that increment at 1 U."
    )
    released: Stock = reads_amount(U)
    leak: Flow = reads_flow(U / T)
    gain = parameter(1, nonnegative=True)
    sensitize = control(target=leak, replace=leak.baseline * (1 + gain * released / (released + 1 * U)))


carrier = cell.stock(lysosome, "active_slc12a9", U)
trapped = cell.stock(lysosome, "ammonium", U)
chloride = cell.stock(lysosome, "chloride", U)
released = cell.stock(cytosol, "released_ammonium_equivalents", U)
transport = AmmoniumExit(carrier=carrier, trapped=trapped, released=released,
                         chloride=chloride, cytosolic=chloride_in)
sensitivity = AmmoniaSensitivity(released=released, leak=conductance.leak)
supply = synthesis(carrier, 0.1 * U / T, source="Assume insertion replaces the 1 U carrier cohort.")
loss = degradation(carrier, 0.1 / T, source="Borrow 10 T lifetime from lysosomal ZnT transport.")
parts: tuple[Component, ...] = (transport, sensitivity, supply, loss)
# Closed illustrative salt pulse over the short interval.
start: dict[Stock, Quantity] = {carrier: 1 * U, trapped: 1 * U, chloride: 1 * U, released: 0 * U}
