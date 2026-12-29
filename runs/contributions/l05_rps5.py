"""P46782. Human processome structures PMID 34516797 place uS7
in the assembling small subunit. Resolve a cohort lacking both
uS7 and uS12. Transfer its set capacity from l05_rps23.sets,
keeping the remaining single-protein route intact. Assume uS7
capture first as an accounting order. The same waiting particle
then accepts plain or hydroxylated RPS23 before A1 cleavage.
Borrow l05_rps23 capture and insertion rates and RPL31 import.
Each stable RPS5 message engages existing translation capacity.
Track ribosomal protein through incorporation, without regenerating
uS7 when processome factors return."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rps23 import waiting
from runs.contributions.l07_sl1 import pre_rrna


class HeadAssembly(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    assembly = parameter(2 / (U * T), nonnegative=True)
    binding = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=assembly * precursor * incomplete,
                    per_cycle=[spend(1, precursor), spend(1, incomplete), form(1, pending)])
    insert = cycle(rate=binding * imported * pending,
                   per_cycle=[spend(1, imported), spend(1, pending), form(1, waiting)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rps5", U)
imported = cell.stock(nucleus, "free_rps5", U)
message = cell.stock(cytosol, "rps5_mrna", U)
engaged = cell.stock(cytosol, "rps5_ribosomes", U)
incomplete = cell.stock(nucleus, "ssu_without_us7_us12", U)
pending = cell.stock(nucleus, "ssu_waiting_us7_us12", U)
reaction = HeadAssembly(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    incomplete=incomplete,
    pending=pending,
    precursor=pre_rrna,
    waiting=waiting,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps5"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    incomplete: 0 * U,
    pending: 0 * U,
}
