"""Replace one preassembled RyR1 unit by four subunits in a muscle pulse.

Compare l03_cav11.ready = 0 U with 4 U subunits against its default
1 U ready, no subunits. Hold sensor and SERCA store inputs fixed. Follow
pulse.release.total. Count subunits + 4*(ready + releasing + spent).
Without triggered or conducting Cav1.1, assembly alone cannot open RyR1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_cav11 import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RyanodineAssembly(Component):
    source = (
        "R03 CPX-3135 P21817(4), Complex properties and Description "
        "(ECO:0005544). Functional tetramers only. PMID 26910427, skeletal "
        "myotubes, supports Cav1.1-dependent SR discharge. Reuse that "
        "direction of coupling without modeling retrograde effects. "
        "Pool completion of prepositioned subunit sets in an irreversible "
        "first-order step. Normalize throughput to tetramers. Choose one T "
        "mean wait, between illustrative sensor movement and pore opening. "
        "Neglect synthesis and retirement during a single gating pulse."
    )
    subunits: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=completion * subunits * 0.25,
        per_cycle=[spend(4, subunits), form(1, available)],
        publish_extent=True,
    )


subunits = cell.stock(cytosol, "sr_ryr1_unassembled_subunits", U)
assembly = RyanodineAssembly(subunits=subunits, available=ready)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {subunits: 0 * U}
