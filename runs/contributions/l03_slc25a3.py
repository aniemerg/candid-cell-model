"""Phosphate transport connects cytosolic phosphate to ATP synthase.

R03 Q00325 row 356734 (TAS) and doi:10.1152/physrev.00001.2024,
SLC25A3 section. Assume electroneutral H2PO4 uptake with one proton.
Debit one respiratory proton equivalent, with no additional voltage
cost. The current shared drive cannot distinguish chemical and electrical
components. Net uptake only, assuming permissive outer membrane transit.

CPX-6125 TIM9-TIM10 hexamer (Complex Portal human table line 680,
ECO:0000353, TIMM10 P62072 x3 and TIMM9 Q9Y5J7 x3, human crystal
structure PMID 16387659). The hexamer moves no ion. It carries a
hydrophobic carrier precursor across the intermembrane space to TIM22,
so the phosphate carrier now reaches the inner membrane through the
shared client slots and grooves of l03_timm9. Routing SLC25A3 this way
is by carrier family and by yeast phosphate carrier import, not shown
for the human protein here. Its cleavable presequence is ignored.
Matrix phosphate and ATP synthase then see slot or groove shortage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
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
precursor, held, engaged = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a3_precursor", "tim_bound_slc25a3", "timm22_slc25a3",
    )
)
# Borrow the one-T capture, handoff and insertion stages of SLC25A20.
# Slot and groove sharing policies stay with their owners.
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("pic_import")
supply = synthesis(precursor, 0.05 * U / T,
                   source="Prior 1 U insertion balance now covers translation and TOM transit only.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative 20 T SAMC lifetime.")
parts: tuple[Component, ...] = (transport, delivery, supply, loss)
# Compare import on and off with initially low versus ample matrix Pi.
# Import contributes one Pi per extent while synthase spends three per turn.
# Reduce free slots or grooves and compare inserted carrier and Pi uptake.
# In transit states start empty, so slot and groove totals stay as their
# owners declare them. Held counts one slot, engaged one groove.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, held: 0 * U, engaged: 0 * U}
