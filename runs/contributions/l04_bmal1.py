"""A defined fraction of CLOCK–BMAL1 transcription drives NAD salvage.

R03 O00327 GO:0000981 and GO:0070888. In mouse tissues and cells
(PMID 19299583), CLOCK binding and clock-dependent Nampt expression
support a link to NAD synthesis. Borrow that direction for the optional
human CLOCK cohort. Use l07_clock's shared rapid occupancy and repression
law. Allocate 1% of each of the two family flows to NAMPT instead of
adding another independent claim on Pol II. Retain the balance between
the two feedback families. No circadian period or reverse feedback
through SIRT1 is assumed.

Track an inducible RNA cohort with synthetic 1 T mean residence. Assume
0.01 U gives half a possible doubling of the existing basal supply,
chosen on the scale of the clock model's low-copy feedback threshold.
The single NAMPT source still pools translation, assembly and import.
The salvage comparison requires PRPP as in l12_nampt.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, external, flow, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions import l07_clock as clock, l12_nampt as salvage
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class ClockAllocation(Component):
    source = "PMID 19299583. Use a fixed share of the occupied CLOCK target budget."
    cry: Flow = reads_flow(U / T)
    per: Flow = reads_flow(U / T)
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    displacer: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    fraction = parameter(0.01, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    retain_cry = control(target=cry, replace=(1 - fraction) * cry.baseline)
    retain_per = control(target=per, replace=(1 - fraction) * per.baseline)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=2 * fraction * ac.elongation.turnover * clock.per_family.of(
            productive, actb, aldh2, active, repressor, displacer,
        ), publish_total=True,
    )
    lose = flow(source=message, target=external("rna_fragments"), rate=turnover * message)
    express = control(target=supply, replace=supply.baseline * (1 + message / (message + 0.01 * U)))


message = cell.stock(nucleus, "clock_nampt_rna", U)
cry, per = (part for part in clock.parts if isinstance(part, clock.ClockOutput))
supply, = (part for part in salvage.parts if isinstance(part, Synthesis) and part.protein.key == salvage.nampt.key)
allocation = ClockAllocation(
    active=clock.clock_bmal1, repressor=clock.cry, displacer=clock.per,
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    cry=cry.transcribe, per=per.transcribe, supply=supply.produce, message=message,
)
parts: tuple[Component, ...] = (allocation,)
start: dict[Stock, Quantity] = {message: 0 * U}
