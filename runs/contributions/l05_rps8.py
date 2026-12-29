"""P62241, PMID 34516797 human SSU processome. Track an eS8
requirement before the existing RPS5 and RPS23 steps. Place
eS8 on captured RNA rather than on a free processing set. Keep
the ordering illustrative. Reallocate sets from l05_rps5.incomplete
and supply a stable RPS8 message. Count one pre-rRNA and one
set in the stalled intermediate until imported eS8 arrives.
Borrow RPL31 import, RPS5 precursor binding and protein capture
at 1/T, 2/(U T) and 4/(U T) respectively. No recycled eS8."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rps5 import pending
from runs.contributions.l07_sl1 import pre_rrna


class Es8Incorporation(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    assembly = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(4 / (U * T), nonnegative=True)
    engage = cycle(rate=assembly * precursor * sets,
                   per_cycle=[spend(1, precursor), spend(1, sets), form(1, captured)])
    install = cycle(rate=loading * captured * imported,
                    per_cycle=[spend(1, captured), spend(1, imported), form(1, pending)],
                    publish_extent=True)


protein = cell.stock(cytosol, "free_rps8", U)
imported = cell.stock(nucleus, "free_rps8", U)
message = cell.stock(cytosol, "rps8_mrna", U)
engaged = cell.stock(cytosol, "rps8_ribosomes", U)
sets = cell.stock(nucleus, "ssu_sets_without_es8_us7_us12", U)
captured = cell.stock(nucleus, "ssu_waiting_es8_us7_us12", U)
reaction = Es8Incorporation(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    sets=sets,
    captured=captured,
    precursor=pre_rrna,
    pending=pending,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps8"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    sets: 0 * U,
    captured: 0 * U,
}
