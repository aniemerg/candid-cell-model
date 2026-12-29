"""R-HSA-1307803. Use the TIMM8A:TIMM13 option (UniProt Q9Y5L4)
for TIMM23 without assuming dependence in all cells. A pulse
competes directly with citrin and aralar before TIMM22 handoff.
Select the matrix import branch for this cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_timm8a import free
from runs.contributions.l03_p5cs import slots
from runs.contributions.l03_timm9 import TIMCarrierDelivery, timm22
from runs.contributions.l03b_timm17a import CorePairing, core, free as timm17a
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PamCompletion(Component):
    source = (
        "One inserted TIMM23 per available channel equivalent with "
        "remaining partners preassembled. Assume one T at unit partners."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=binding * partners * subunit,
                     per_cycle=[move(1, subunit, channel), spend(1, partners)], publish_extent=True)


precursor, held, engaged, inserted, partners = (
    cell.stock(matrix, name, U) for name in (
        "ims_timm23_precursor", "timm8a_bound_timm23", "timm22_engaged_timm23",
        "inserted_timm23", "pam_sets_lacking_timm23",
    )
)
# Borrow the one-T stages of carrier delivery. Add held and engaged
# to TIMM8A and TIMM22 balances respectively. Newly completed slots
# can capture ALDH18A1. Omit retirement over this import pulse.
# UPB-O14925-Q99595 (PMID 15044455, from the record) names TIMM17A as
# the other core membrane subunit, which the preassembled partner set
# used to absorb: the inserted TIMM23 now pairs with a free TIMM17A
# chain from l03b_timm17a first, and the set completes the channel
# from that pair. Each finished slot therefore holds one TIMM17A,
# which belongs in the slot balance and not in the free pool. With an
# empty chain pool no pair forms and no new slot appears. The generic
# PamCompletion class is unchanged, as five other modules reuse it.
parts: tuple[Component, ...] = (
    TIMCarrierDelivery(free=free, client=precursor, held=held, gate=timm22,
                       engaged=engaged, inserted=inserted).named("timm23_import"),
    CorePairing(subunit=inserted, chain=timm17a, pair=core).named("timm17a_timm23_core"),
    PamCompletion(subunit=core, partners=partners, channel=slots),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, held, engaged, inserted, partners)}
