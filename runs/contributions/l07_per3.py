"""R-HSA-9909374 and PMID 12032351, CLOCK activation of mouse Per promoters.

Resolve the last third of l07_clock's PER budget after NAMPT allocation.
Apply DBP and ZNF704 only to the remaining PER1/2 messages there. Reuse
the active CLOCK pool with coactivator availability implicit.

PMID 10837028, mammalian cells. PER3 permits PER1 or PER2 nuclear entry
without CRY. Assume concerted pairing and arrival, return on breakup,
and free monomers only for CK1 recruitment. Increasing PER3 loading can
hold more PER1/2 in the nuclear pair and reduce free repressor available
to the existing CRY pathway. Include the pair once in each protein total.
Other, rapid traffic of PER1/2 is retained in the clock approximation.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow
from runs import accessibility as ac
from runs.contributions import l07_clock as clock, transcription as tx, translation as tr
from runs.contributions.l04_bmal1 import allocation
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Per3Output(clock.ClockOutput):
    source = "R-HSA-9909374. Assume equal basal promoter weights for the three PER genes."
    transcribe = flow(
        source=external("implicit_nucleotides"), target=clock.ClockOutput.message,
        rate=(1 - allocation.fraction) * ac.elongation.turnover * clock.per_family.of(
            clock.ClockOutput.productive, clock.ClockOutput.actb, clock.ClockOutput.aldh2,
            clock.ClockOutput.activator, clock.ClockOutput.cry, clock.ClockOutput.per,
        ) / 3,
        publish_total=True,
    )


class PeriodEntry(BAF45Binding):
    source = "PMID 10837028. Assume effective 1/(U T) pairing and entry, 2 T nuclear residence."


message = cell.stock(cytosol, "per3_mrna", U)
inactive = cell.stock(cytosol, "inactive_per3_mrna", U)
engaged = cell.stock(cytosol, "per3_ribosomes", U)
per3 = cell.stock(cytosol, "per3", U)
pair = cell.stock(nucleus, "per3_per1_or_per2", U)
parts: tuple[Component, ...] = (
    Per3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               activator=clock.clock_bmal1, cry=clock.cry, per=clock.per, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("per3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=per3).named("translate_per3"),
    degradation(per3, 0.25 / T, source="Assume the 4 T mean lifetime of other PER proteins."),
    PeriodEntry(scaffold=per3, partner=clock.per, assembled=pair),
    RemodelerAccess(pool=per3).named("per3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, per3, pair)}
