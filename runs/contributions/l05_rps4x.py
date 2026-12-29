"""P62701, human SSU structure PMID 34516797. Functional substitution
of human eS4 forms in hamster cells (doi:10.1038/ng0793-268)
supports alternate occupancy. Assume equal insertion rates, no
claim of equal endogenous dosage. Supply nuclear Y protein only
where expressed and compare at fixed RPS4X template. Move capacity
from l05_rps8.sets into the cohort missing eS4. Both branches enter
the same eS8-limited state and retain one eS4. Compare extents to
recover isoform contributions after merging. Borrow RPL31 import
and eS8 capture parameters. Allow two precursor departures per T."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rps8 import captured
from runs.contributions.l07_sl1 import pre_rrna


class Es4Selection(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    partition = share(pending, capacity=ceiling * pending, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(4 / (U * T), nonnegative=True)
    engage = cycle(rate=association * precursor * incomplete,
                   per_cycle=[spend(1, precursor), spend(1, incomplete), form(1, pending)])
    insert_x = cycle(rate=loading * pending * imported,
                     per_cycle=[spend(1, pending), spend(1, imported), form(1, captured)],
                     publish_extent=True)
    insert_y = cycle(rate=loading * pending * y,
                     per_cycle=[spend(1, pending), spend(1, y), form(1, captured)],
                     publish_extent=True)


protein = cell.stock(cytosol, "free_rps4x", U)
imported = cell.stock(nucleus, "free_rps4x", U)
message = cell.stock(cytosol, "rps4x_mrna", U)
engaged = cell.stock(cytosol, "rps4x_ribosomes", U)
y = cell.stock(nucleus, "free_rps4y1", U)
incomplete = cell.stock(nucleus, "ssu_without_es4_es8_us7_us12", U)
pending = cell.stock(nucleus, "ssu_waiting_es4", U)
reaction = Es4Selection(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    y=y,
    incomplete=incomplete,
    pending=pending,
    precursor=pre_rrna,
    captured=captured,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps4x"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    y: 0 * U,
    incomplete: 0 * U,
    pending: 0 * U,
}
