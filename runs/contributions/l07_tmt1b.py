"""Endogenous sulfur recycling at the cytosolic ER face.

Q6UX53 RHEA:87155, PMID 33649426. The reported 146.2 µM value
concerns hydrogen sulfide, while 25.5 µM concerns another thiol.
The shared sulfide ledger does not resolve protonation or volume.
Use an effective response with that uncertainty folded into 1 U.
Assume rapid nucleocytosolic exchange of SAM and SAH.

Follow sulfur released by l11_sumf1 with or without methylation.
Sulfur equivalents across l02_selenbp1's two forms remain constant
during recycling. Each pass consumes one donor, and subsequent
oxidation draws on the same finite oxygen as ALKBH6. Both routes
release carbon into the common cytosolic formaldehyde ledger.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_selenbp1 import sulfur, substrate
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SulfurTransfer(Component):
    source = "Q6UX53. Assume independent 1 U half responses and SELENBP1-scale 1/T turnover."
    active: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    methylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recycle = cycle(
        rate=turnover * active * (available / (1 * U + available)) * (donor / (1 * U + donor)),
        per_cycle=[move(1, available, methylated), move(1, donor, spent)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_tmt1b", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.1 * U / T, source="Assume cytosolic supply including membrane association."),
    degradation(enzyme, 0.1 / T, source="Borrow SELENBP1 10 T lifetime."),
    SulfurTransfer(active=enzyme, available=sulfur, methylated=substrate, donor=sam, spent=sah).named("tmt1b_sulfurtransfer"),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
