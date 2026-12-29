"""Sterol-sensitive retention of the same SREBF2-SCAP that feeds TM7SF2.

R03 CPX-25748 Description and Complex properties (inferred ECO:0005547).
Use effective sites with unresolved (0) multiplicities. PMID 19041766
reports a switch near 5 mol% ER cholesterol in cultured cells, shifting
with INSIG1 abundance. PMID 28841344 describes cooperativity near four.
Borrow this response shape for effective INSIG2 capture, without assigning
a measured INSIG2 affinity or dose response to the human variant.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_insig1 import er2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Insig2Retention(Component):
    source = (
        "CPX-25748. Buffered membrane cholesterol as a molar fraction. "
        "Ignore oxysterols and turnover during the SCAP pulse. Reuse "
        "INSIG1 synthetic maximal capture and dissociation scales and "
        "its existing proportional allocation of mobile SREBF2-SCAP."
    )
    mobile: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    cholesterol = parameter(0.05, within=(0, 1))
    midpoint = parameter(0.05, within=(0.001, 1))
    capture = parameter(1.8 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    _fourth = cholesterol * cholesterol * cholesterol * cholesterol
    _response = _fourth / (_fourth + midpoint * midpoint * midpoint * midpoint)
    retain = cycle(
        rate=capture * mobile * available * _response,
        per_cycle=[spend(1, mobile), spend(1, available), form(1, retained)],
        publish_extent=True,
    )
    detach = cycle(
        rate=release * retained,
        per_cycle=[spend(1, retained), form(1, available), form(1, mobile)],
    )


available = cell.stock(cytosol, "er_insig2_available", U)
held = cell.stock(cytosol, "insig2_srebf2_scap", U)
retention = Insig2Retention(mobile=er2, available=available, retained=held)
parts: tuple[Component, ...] = (retention,)
# Compare 3 vs 7 mol% with an added site and an er2 pulse at fixed INSIG1
# background. Count held in both site and SREBF2 totals. No added sites
# by default so the two original INSIG1 cargo pulses remain symmetric.
start: dict[Stock, Quantity] = {available: 0 * U, held: 0 * U}
