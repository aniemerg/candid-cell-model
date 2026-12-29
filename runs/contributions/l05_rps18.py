"""P62269 PMID 23636399. Count one uS13 in each selected subunit.
Assume nuclear insertion before RIOK2 entry for this cohort, without
asserting a requirement for direct factor contact. Stable message
uses cytosolic translation. Borrow RPL31 import and RIOK2 encounter
rates. For explicit head occupancy set rio.entry.association to zero
and keep the independent recruitment coefficient here. Include the
committed stock in pre-40S totals but count uS10 and RIOK2 only
from loading onward. Other export routes retain implicit uS13."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions import l06_riok2 as rio


class Us13Insertion(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    us10: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    capture = parameter(2 / (U * T), nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * imported * immature,
                 per_cycle=[spend(1, imported), spend(1, immature), form(1, committed)])
    load = cycle(rate=recruitment * committed * factor * rio.entry.incorporation * us10,
                 per_cycle=[spend(1, committed), spend(1, factor), spend(1, us10), form(1, loaded)],
                 publish_extent=True)


protein = cell.stock(cytosol, "free_rps18", U)
imported = cell.stock(nucleus, "free_rps18", U)
message = cell.stock(cytosol, "rps18_mrna", U)
engaged = cell.stock(cytosol, "rps18_ribosomes", U)
committed = cell.stock(nucleus, "us13_pre40s", U)
reaction = Us13Insertion(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    committed=committed,
    immature=rio.ss.immature,
    factor=rio.factor,
    us10=rio.us10,
    loaded=rio.loaded,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps18"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    committed: 0 * U,
}
