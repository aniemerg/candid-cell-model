"""Couple a POGZ-associated chromatin interval to a SLITRK reporter.

Q7Z3K3 protein binding GO:0005515. Mouse telencephalon expression and
occupancy plus human fetal cortex chromatin mapping (PMC9512081 Fig 4)
motivate the SLITRK family as a pooled reporter. Transfer the direction
of the accessibility effect from mouse. Do not assume direct recognition
of a particular human sequence. Track only the POGZ-associated fraction,
with partner identity unresolved. Assume local accessibility persists
for a mean 1 T after factor departure before the site becomes available
again. Global opening gates initial capture as in the NKX2-8 example.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.nuclear_inventory import cell, nucleus


class PogzAccess(Component):
    source = "PMC9512081. Treat occupied and recently vacated sites as equally permissive."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    recent: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=binding * free * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, vacant), spend(1, free), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, recent)],
    )
    reset = flow(source=recent, target=vacant, rate=closing * recent)


class SlitrkOutput(Component):
    source = "Q7Z3K3. Assign the accessible reporter a small background Pol II share."
    bound: Stock = reads_amount(U)
    recent: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(
        source=external("implicit_nucleotides"), target=rna,
        rate=ac.elongation.turnover * productive * (bound + recent) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


free = cell.stock(nucleus, "available_pogz", U)
vacant = cell.stock(nucleus, "slitrk_available", U)
bound = cell.stock(nucleus, "slitrk_pogz", U)
recent = cell.stock(nucleus, "slitrk_recently_bound", U)
rna = cell.stock(nucleus, "slitrk_reporter_rna", U)
parts: tuple[Component, ...] = (
    PogzAccess(free=free, vacant=vacant, bound=bound, recent=recent, opened=ac.opened, closed=ac.closed),
    SlitrkOutput(bound=bound, recent=recent, productive=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna),
)
# Conditional factor pulse and a 0.1% reporter weight.
start: dict[Stock, Quantity] = {free: 0 * U, vacant: 0.001 * U, bound: 0 * U, recent: 0 * U, rna: 0 * U}
