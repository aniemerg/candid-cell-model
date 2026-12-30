"""Human inner membrane GC2, Q9H1K4 RHEA:70955.

PMID 11897791, reconstituted carrier glutamate Km 0.26 mM and
Vmax 15.7 micromol/min/g. Assume 1 mM per U accessible cytosolic
glutamate and rapid outer membrane equilibration. Do not convert
carrier mass to U. Follow net uptake in the inward proton gradient
regime, omitting exchange and reversal. Debit one respiratory proton
equivalent rather than a second charge cost for electroneutral import.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_ears2 import glutamate as inside
from runs.contributions.l08_vglut1 import glutamate as outside
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamateSymport(Component):
    source = (
        "Assume common drive with SLC25A3. At eight gradient units "
        "choose half-maximal turnover of 1/T per carrier. Matrix "
        "glutamate can enter GLUD1 or EARS2 while less remains for GCL."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    transport = cycle(
        rate=turnover * carrier * drive / (8 * U + drive) * outside / (0.26 * U + outside),
        per_cycle=[move(1, outside, inside), spend(1, drive)], publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a18", U)
entry = GlutamateSymport(carrier=active, outside=outside, inside=inside, drive=gradient)
parts: tuple[Component, ...] = (
    entry,
    synthesis(active, 0.05 * U / T, source="Assume balanced insertion of 1 U inner membrane GC2."),
    degradation(active, 0.05 / T, source="Borrow phosphate carrier lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_slc25a18 = measured_lifetime("SLC25A18", active)
parts = life_slc25a18.renew(parts)
start.update(life_slc25a18.start)
