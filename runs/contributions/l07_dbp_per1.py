"""R-HSA-9929321. The shared DBP translation product can activate PER1.

PMID 10848603, mouse promoter binding and reporter data. Transfer
activation direction conditionally to a human cell with a competent
D-box. Treat dimerization and site occupancy as fast and dilute relative
to the nuclear DBP pool. No loss of factor upon transcription.

Split the PER family evenly as in l07_znf704. Only PER1 can capture
additional weight, capped by its unused third of the PER allocation.
At saturating DBP the PER2 block still removes its original share.
PER3 uses its own third in l07_per3. Hold CLOCK availability fixed to isolate this feed-forward response.
"""
from cellmodel import Component, Quantity, Stock, U, function
from runs.nuclear_inventory import cell, nucleus


dbp = cell.stock(nucleus, "dbp_transcription_factor", U)
start: dict[Stock, Quantity] = {dbp: 0 * U}
parts: tuple[Component, ...] = ()


@function(units_of="weight")
def per1_weight(weight: Quantity, productive: Quantity, actb: Quantity,
              aldh2: Quantity, protein: Quantity, half: Quantity) -> Quantity:
    maximum = productive * (0.125 * U / (actb + aldh2 + 1 * U))
    occupancy = protein * protein / (protein * protein + half * half)
    return (weight + (maximum - weight) * occupancy) / 3


@function(units_of="weight")
def per2_weight(weight: Quantity, vacant: Quantity, blocked: Quantity) -> Quantity:
    total = vacant + blocked
    return weight * (vacant / total) / 3 if total.value else 0 * U
