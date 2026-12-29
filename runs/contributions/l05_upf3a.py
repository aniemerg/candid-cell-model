"""Q9H1J1. PMID 35451084 supports redundant UPF3 paralog
activity in human cells. Resolve an optional EJC-associated branch
only. UPF3A competes with UPF3B for eligible messages and reader
sets, then holds one available UPF2 until handoff. UPF2 here is
the fraction assigned to the resolved branch, outside the buffered
background. Keep existing EJC-independent selection. Assume rapid
EJC reuse across compartments and stable factors during this pulse.

Borrow UPF3B unit-input capture and 1 T handoff. Assume UPF2
recruitment or reversible escape each take 1 T at unit partners.
Count each intermediate once in the message, EJC and UPF3A totals."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l10_upf3b import message
from runs.contributions.l04_ejc import free
from runs.contributions.l04_smg1 import qualifying


class JunctionBackup(Component):
    source = __doc__
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    upf2: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    engagement = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    choice = share(held, capacity=limit * held, grant=proportional)
    select = cycle(rate=capture * factor * message * reader,
                   per_cycle=[spend(1, factor), spend(1, reader), move(1, message, held)])
    escape = cycle(rate=release * held,
                   per_cycle=[form(1, factor), form(1, reader), move(1, held, message)])
    engage = cycle(rate=engagement * held * upf2,
                   per_cycle=[move(1, held, committed), spend(1, upf2)])
    handoff = cycle(rate=release * committed,
                    per_cycle=[move(1, committed, selected), form(1, factor),
                               form(1, reader), form(1, upf2)], publish_extent=True)


factor = cell.stock(cytosol, "free_upf3a", U)
held = cell.stock(cytosol, "upf3a_ejc_rna", U)
upf2 = cell.stock(cytosol, "available_upf2", U)
committed = cell.stock(cytosol, "upf2_upf3a_ejc_rna", U)
reaction = JunctionBackup(
    factor=factor,
    held=held,
    upf2=upf2,
    committed=committed,
    message=message,
    reader=free,
    selected=qualifying,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    factor: 0 * U,
    held: 0 * U,
    upf2: 0 * U,
    committed: 0 * U,
}
