"""P62847. Human cells PMID 18230666 implicate eS24 in 5' ETS
processing. Trace the site 2 first route (doi:10.3390/biom8040123)
through the same MRP pool as l04_rpp40. Ignore earlier spacer
trimming. Each split yields one large coding set and one 30S
precursor. Without eS24 this portion cannot enter l06_rps15a.
Treat eS24 insertion before RPS15A as a conditional ordering.
That route alone releases the 5' spacer and supplies RPS19.
Set diversion to 1/(U T) to select this branch at the RPL31
encounter scale. Default zero preserves the existing split.
Borrow RPL31 import and RPS15A loading. One stable template pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_processome import remainder
from runs.contributions.l07_sl1 import pre_rrna
from runs.contributions.l04_rpp40 import mrp
from runs.contributions.l06_rps15a import substrate


class EarlySeparation(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    mrp: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    diversion = parameter(0 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=diversion * mrp * precursor,
                  per_cycle=[spend(1, precursor), form(1, pending), form(1, remainder)],
                  publish_extent=True)
    license = cycle(rate=loading * pending * imported,
                    per_cycle=[spend(1, pending), spend(1, imported), form(1, substrate)],
                    publish_extent=True)


protein = cell.stock(cytosol, "free_rps24", U)
imported = cell.stock(nucleus, "free_rps24", U)
message = cell.stock(cytosol, "rps24_mrna", U)
engaged = cell.stock(cytosol, "rps24_ribosomes", U)
pending = cell.stock(nucleus, "30s_waiting_rps24", U)
reaction = EarlySeparation(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    pending=pending,
    mrp=mrp,
    precursor=pre_rrna,
    remainder=remainder,
    substrate=substrate,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps24"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    pending: 0 * U,
}
