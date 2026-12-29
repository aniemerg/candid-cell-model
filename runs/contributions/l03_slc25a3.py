"""Phosphate transport connects cytosolic phosphate to ATP synthase.

R03 Q00325 row 356734 (TAS) and doi:10.1152/physrev.00001.2024,
SLC25A3 section. Assume electroneutral H2PO4 uptake with one proton.
Debit one respiratory proton equivalent, with no additional voltage
cost. The current shared drive cannot distinguish chemical and electrical
components. Net uptake only, assuming permissive outer membrane transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_respiration import gradient, phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhosphateSymport(Component):
    source = (
        "GO:0015317. Approximate dilute Pi uptake with a rate proportional "
        "to available drive. At the eight-proton cost of one synthase rotation "
        "and unit carrier choose 1/T fractional import. Synthetic pooled isoforms."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(0.125 / (U * U * T), nonnegative=True)
    import_pi = cycle(
        rate=activity * carrier * outside * drive,
        per_cycle=[spend(1, outside), spend(1, drive), form(1, inside)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a3", U)
transport = PhosphateSymport(carrier=active, outside=phosphate_c, inside=phosphate, drive=gradient)
supply = synthesis(active, 0.05 * U / T, source="Balanced carrier insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative 20 T SAMC lifetime.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Compare import on and off with initially low versus ample matrix Pi.
# Import contributes one Pi per extent while synthase spends three per turn.
start: dict[Stock, Quantity] = {active: 1 * U}
