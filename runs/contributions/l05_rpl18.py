"""Q07020 PMID 25957688 supports eL18 occupancy. Borrow early
uL3 then eL18 assembly from yeast (PMC5961077), with no assigned
human interval. Use l05_rpl3 imported protein and one shared large
coding set. For the two-protein cohort set l05_rpl3.reaction.capture
to zero and diversion to 1/(U T). One eL18 from a stable template pulse completes each
waiting particle. Count both proteins through METTL18 modification
and export. eL18 is separate from the uL18 in the 5S RNP.
Reuse RPL31 import and loading rates, 2/T access to nuclear uL3."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rpl3 import imported as ul3
from runs.contributions.l05_mettl18 import bare
from runs.contributions.l05_processome import remainder


class EarlyLargeAssembly(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    ul3: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    partition = share(ul3, capacity=ceiling * ul3, grant=proportional)
    diversion = parameter(0 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    start_particle = cycle(rate=diversion * ul3 * remainder,
                           per_cycle=[spend(1, ul3), spend(1, remainder), form(1, pending)])
    insert = cycle(rate=capture * pending * imported,
                   per_cycle=[spend(1, pending), spend(1, imported), form(1, bare)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rpl18", U)
imported = cell.stock(nucleus, "free_rpl18", U)
message = cell.stock(cytosol, "rpl18_mrna", U)
engaged = cell.stock(cytosol, "rpl18_ribosomes", U)
pending = cell.stock(nucleus, "ul3_waiting_el18", U)
reaction = EarlyLargeAssembly(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    pending=pending,
    ul3=ul3,
    bare=bare,
    remainder=remainder,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl18"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    pending: 0 * U,
}
