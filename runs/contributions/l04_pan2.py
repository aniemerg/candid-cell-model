"""Track an 80-A subset within the translation-competent ALDH2 pool.

R-HSA-430021 estimates 200 to 80 residues. Human cytoplasmic enzyme
work (PMID 14583602) supports PABP stimulation. Assume PABP-coated
incoming ALDH2 with these illustrative lengths, no ALDH2 specificity
and a sequential pathway. Each trim releases 120 AMP, leaving one
active message. Only the trimmed subset undergoes final shortening.
The existing inactivation flow remains the sole RNA transfer. Track
loss of the subset label at the same rate. Incoming poly(A) is implicit
in the message supply. R-HSA-429992
and PMID 10882133 (cap effect in vitro) motivate PARN for a subset
with accessible caps. Use 12 A as a representative 10-15 A endpoint.
Assume the other late route reaches the same length. One complete
pass returns 188 AMP, leaving 12 residues on each inactive RNA.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form,
    parameter, reads_amount, reads_flow, spend, spend,
)
from runs.contributions import l05_dtd1 as products, translation as tr
from runs.contributions.l04_ksrp import parn
from runs.contributions.l04_tent4a import unmarked
from runs.expression_inventory import aldh2_mrna, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InitialShortening(Component):
    source = (
        "R-HSA-430021. Assume two equal mean 2 T stages to preserve "
        "the original 4 T mean at 1 U active PAN2-PAN3."
    )
    enzyme: Stock = reads_amount(U)
    parn: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    shortening: Flow = reads_flow(U / T)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    # Equal late contributions at unit PARN. Cap availability and
    # transient eIF4F displacement are included in this effective rate.
    parn_rate = parameter(0.25 / (U * T), nonnegative=True)
    other = parameter(0.25 / T, nonnegative=True)
    trim = cycle(
        rate=activity * enzyme * unmarked.of(message, trimmed),
        per_cycle=[form(1, trimmed), form(120, amp)], publish_extent=True,
    )
    _late = (parn_rate * parn + other) * trimmed
    shorten = control(target=shortening, replace=_late)
    retire = cycle(rate=_late, per_cycle=[spend(1, trimmed), form(68, amp)], publish_extent=True)


active = cell.stock(cytosol, "active_pan2_pan3", U)
trimmed = cell.stock(cytosol, "aldh2_80a_subset", U)
route = InitialShortening(enzyme=active, parn=parn, message=aldh2_mrna, trimmed=trimmed,
                          amp=products.amp, shortening=tr.aldh2_decay.inactivate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced delivery of assembled PAN2-PAN3."),
    degradation(active, 0.1 / T, source="Borrow 10 T free TENT4A lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, trimmed: 0 * U}
