"""Recruit the nuclear-accessible RanGAP1 cohort to the shared envelope.

R-HSA-3000449 uses two SUMO1-charged UBE2I and yields two free UBE2I
per modified homodimer. PMIDs 9497385 and 9019411 support UBC9 E2
transfer and subsequent RanBP2 targeting. Use the existing l10_ubc9_k14
one-chain tag reactions twice per recruited pair. This is a distinct
input from the unmodified envelope dimers in l08_ran_fusion. Do not
initialize both with the same material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_hnrnpc import ranbp2
from runs.contributions.l08_ran_fusion import gap
from runs.contributions.l10_ubc9_k14 import tag_gap


class RanGapTargeting(Component):
    source = (
        "Assume two modified chain equivalents yield one local dimer. "
        "This accounting does not establish the timing of dimerization. "
        "Approximate docking by rapid reversible encounters with abundant "
        "RanBP2 sites, neglecting their depletion. Borrow 1 T transfer "
        "time at unit chain and RanBP2. Existing editing returns dimers "
        "to the envelope precursor state and releases two SUMO1."
    )
    tagged: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    recruitment = parameter(0.5 / (U * U * T), nonnegative=True)
    recruit = cycle(
        rate=recruitment * tagged * tagged * scaffold,
        per_cycle=[spend(2, tagged), form(1, localized)], publish_extent=True,
    )


# At matched accessible chains vary conventional vs K14-modified UBC9
# and follow XPOT unloading. Include two chains per envelope dimer.
target = RanGapTargeting(tagged=tag_gap, scaffold=ranbp2, localized=gap)
parts: tuple[Component, ...] = (target,)
start: dict[Stock, Quantity] = {}
