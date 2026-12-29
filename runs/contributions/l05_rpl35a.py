"""P18077. Human cell pre-rRNA data PMID 18535205 implicate RPL35A
in 28S and 5.8S maturation. PMID 32669547 supports retention in
pre-60S. Trace one copy per selected ITS2-processed set, with the
order of protein capture a bookkeeping choice. Other assembly channels
keep implicit RPL35A. Compare a stable template pulse at matched
eL31 and uL15, including its initial demand on translation.free.
Borrow RPL31 import, loss and capture coefficients, then the TEX10
joint maturation coefficient. Count bound RNA until handoff and
retain all three proteins in the GTPBP4 particle."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr, l05_tex10 as rix


class Rpl35Insertion(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    bind = cycle(rate=capture * imported * processed,
                 per_cycle=[spend(1, imported), spend(1, processed), form(1, bound)])
    mature = cycle(rate=rix.reaction.maturation * bound * el31 * ul15,
                   per_cycle=[spend(1, bound), spend(1, el31), spend(1, ul15), form(1, particle)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rpl35a", U)
imported = cell.stock(nucleus, "free_rpl35a", U)
bound = cell.stock(nucleus, "rpl35a_processed_rrna", U)
message = cell.stock(cytosol, "rpl35a_mrna", U)
engaged = cell.stock(cytosol, "rpl35a_ribosomes", U)
reaction = Rpl35Insertion(
    protein=protein,
    imported=imported,
    bound=bound,
    message=message,
    engaged=engaged,
    processed=rix.processed,
    el31=rix.l05_rpl31.imported,
    ul15=rix.l06_rpl27a.nuclear,
    particle=rix.l06_gtpbp4.particle,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl35a"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 cytosolic loss before import."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    bound: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
}
