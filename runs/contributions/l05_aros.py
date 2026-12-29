"""Q86WX3 PMID 34516797, PMC3627601 human cell AROS and
RPS19-dependent 21S processing. Resolve a reversible nucleolar
RPS19:AROS unit. Assume assistance doubles the effective rate of
productive encounters, with basal processing retained for unbound
RPS19. This tests a recruitment hypothesis, not nuclease activity.
Assume release of AROS at processing and RPS19 incorporation.

Borrow l05_rrp1 baseline of 1/(U T) and a 2 T binding residence.
Vary AROS at fixed RPS19 and follow spacer, pre-40S and RIOK1
substrate. Count RPS19 in free, held and both processing extents.
No additional release of large RNA or processome sets."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_rrp1 import waiting, protein, spacer
from runs.contributions.l05_processome import immature
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import synthesis, degradation


class ArosAssistance(Component):
    source = __doc__
    aros: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    spacer: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    processing = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=association * aros * protein,
                    per_cycle=[move(1, aros, held), spend(1, protein)])
    dissociate = cycle(rate=release * held,
                       per_cycle=[move(1, held, aros), form(1, protein)])
    assist = cycle(rate=processing * held * waiting,
                   per_cycle=[move(1, waiting, immature), form(1, spacer), move(1, held, aros)],
                   publish_extent=True)


aros = cell.stock(nucleus, "available_rps19bp1", U)
held = cell.stock(nucleus, "aros_rps19", U)
reaction = ArosAssistance(
    aros=aros,
    held=held,
    waiting=waiting,
    protein=protein,
    spacer=spacer,
    immature=immature,
)
parts: tuple[Component, ...] = (reaction, 
    *(Access(pool=s).named("aros_" + label) for s, label in
      ((protein, "rps19"), (waiting, "21s"), (aros, "free"), (held, "pair"))),
    synthesis(aros, 0 * U / T, source="Optional nucleolar delivery."),
    degradation(aros, 0.1 / T, source="Match RRP1 free 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    aros: 0 * U,
    held: 0 * U,
}
