"""R-HSA-1299484. TIMM8A:TIMM13 delivery of citrin and aralar1.

PMID 15254020 supports these two clients. Use TIMM8A only, one
effective client per assumed 3:3 complex. Niu et al. PMID 35579278
EV2 Tab3 total primary hepatocyte copies of TIMM8A and TIMM13
give a generous upper bound of min(675000,982000)/3 complexes.
Use that ratio to 8850000 citrin copies as a capacity scenario
at 1 U citrin. Other partners, immature protein and inactive
molecules can all lower it. Do not recalibrate existing aralar.

Index IMS by matrix. Assume TOM transit completed, direct passage
to the common TIMM22 gate, permissive membrane potential and rapid
activation after insertion. Add pulse precursors only, retaining
background replacement and carrier loss in l03. Conserve chaperones
over this pulse relative to TIMM13 ~80 h (PMID 29449567) using the
l03_slc25a13 clock of ten minutes/T.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_slc25a12 import active as aralar
from runs.contributions.l03_slc25a13 import active as citrin
from runs.contributions.l03_timm9 import TIM22Access, TIMCarrierDelivery, timm22
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AspartateCarrierDelivery(TIMCarrierDelivery):
    source = "Borrow TIM9 one-T stages at unit partner availability for both paralogs."


free, a, c, held_a, held_c, gate_a, gate_c = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "ims_timm8a_timm13", "ims_slc25a12_precursor", "ims_slc25a13_precursor",
        "ims_timm8a_aralar", "ims_timm8a_citrin", "timm22_slc25a12", "timm22_slc25a13",
    )
)
parts: tuple[Component, ...] = (
    TIM22Access(gate=free).named("timm8a_access"),
    AspartateCarrierDelivery(free=free, client=a, held=held_a, gate=timm22,
                             engaged=gate_a, inserted=aralar).named("aralar_import"),
    AspartateCarrierDelivery(free=free, client=c, held=held_c, gate=timm22,
                             engaged=gate_c, inserted=citrin).named("citrin_import"),
)
# Compare citrin insertion at fixed c across a pulses. Free plus
# held_a plus held_c is fixed. Both gate states count in TIMM22 totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[free] = (225000 / 8850000) * U
