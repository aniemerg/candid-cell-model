"""Q96AQ8. Cell Reports S2211124716304776 reports MCU and EMRE
binding and a scaffolding role in mammalian cells. Test this role
in an optional human channel cohort only. Preserve the existing
unassisted assembly path. No direct Ca transport by MCUR1 or
change to membrane potential or mature channel gating.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_smdt1 import bare, free, awaiting_sensor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldDelivery(Component):
    source = (
        "Select one MCUR1 site per EMRE. Reserve EMRE before "
        "docking to a three-EMRE tetramer and release scaffold "
        "at handoff. Borrow the unassisted unit encounter scale "
        "and allow 2 T residence if no pore arrives. Hold mature "
        "MCUR1 supply fixed over the short assembly pulse."
    )
    scaffold: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * scaffold * subunit,
                 per_cycle=[move(1, scaffold, held), spend(1, subunit)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, scaffold), form(1, subunit)])
    dock = cycle(rate=on * held * pore,
                 per_cycle=[move(1, held, scaffold), move(1, pore, ready)], publish_extent=True)


factor = cell.stock(matrix, "inner_membrane_mcur1", U)
held = cell.stock(matrix, "mcur1_emre", U)
# UPB-Q96AQ8-Q9H4I9 asks what the MCUR1-SMDT1 association does to another
# route. The scaffold route above was written as an optional cohort and left
# inert: inner_membrane_mcur1 started at zero with no supply anywhere in the
# cell, so no EMRE was ever reserved and no pore reached awaiting_sensor
# through it. Mature MCUR1 abundance now has one owner here, which is what
# the scaffolding claim needs to act on the channel. Measured: MCUR1 is
# present in human cells at 7.09e+04 total copies per primary hepatocyte
# (Niu et al. 2022, PMID 35579278, EV2 Tab3 row 7953, estimated median of 3),
# so the factor is not scarce relative to EMRE and MCU. Assumed: the mapping
# of those copies onto U, taken as 1 U of mature inner-membrane scaffold at
# steady state, consistent with the unit pools the assembly files use; the
# copy number is not divided by compartment, ploidy or active fraction.
# Borrowed: the first-order loss, 0.05/T, from the free MAIP1 lifetime used
# in l03_maip1 for another small matrix-facing assembly factor, since no
# MCUR1 half-life was located in Mathieson et al. (PMID 29449567, Data 2).
# The supply absorbs transcription, cytosolic translation, TOM/TIM import
# and membrane insertion, none of which are modeled for MCUR1; it is not a
# second route for any process that already has an owner. The start stays at
# zero, so the scaffold accumulates within a run rather than being present
# from the first step. Implemented and not executed in this run.
mcur1_loss = 0.05 / T
parts: tuple[Component, ...] = (
    ScaffoldDelivery(scaffold=factor, subunit=free, held=held, pore=bare, ready=awaiting_sensor),
    Access(pool=held).named("mcur1_delivery_access"),
    Access(pool=bare).named("mcur1_mcu_access"),
    synthesis(factor, mcur1_loss * (1 * U), source="Balance 1 U mature MCUR1; see the note above."),
    degradation(factor, mcur1_loss, source="Borrow the free MAIP1 lifetime of l03_maip1."),
)
# Compare EMRE loss to m-AAA and MICU recruitment as factor
# increases. Add held to the EMRE balance. Each completed pore
# consumes one more EMRE before sensor-dependent uptake can spend
# two electrical drive units per calcium ion.
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}

parts = (*parts, *shared_draws(factor))
