"""P62263. Human hCINAP/RPS14 interaction and 18S-E processing
doi:10.1038/ncomms12310. Assume nuclear capture of imported uS11
temporarily excludes AK6 from adenylate exchange. Pool ATP-dependent
release, incorporation and export with one NOB1-PNO1 set. This places
the step before RIOK1 without assigning cleavage to hCINAP.
Compare stable template pulses at matched immature particles, with
direct RIOK1 export disabled for this cohort. Reuse AK6 supply, loss
and nucleocytosolic ATP. One ATP per release assumed. Borrow 1/T
import and unit-input encounters, 2 T reversible binding lifetime."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l10_ak6 import active
from runs.contributions import l05_riok1 as rio


class Us11Delivery(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    partition = share(bound, capacity=ceiling * bound, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = cycle(rate=binding * enzyme * imported,
                    per_cycle=[spend(1, enzyme), spend(1, imported), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, enzyme), form(1, imported)])
    deliver = cycle(
        rate=maturation * bound * immature * sets * atp,
        per_cycle=[spend(1, bound), spend(1, immature), spend(1, sets), spend(1, atp),
                   form(1, enzyme), form(1, late), form(1, adp), form(1, pi)], publish_extent=True,
    )


protein = cell.stock(cytosol, "free_rps14", U)
imported = cell.stock(nucleus, "free_rps14", U)
message = cell.stock(cytosol, "rps14_mrna", U)
engaged = cell.stock(cytosol, "rps14_ribosomes", U)
bound = cell.stock(nucleus, "ak6_rps14", U)
reaction = Us11Delivery(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    bound=bound,
    enzyme=active,
    immature=rio.immature,
    sets=rio.sets,
    late=rio.late,
    atp=rio.atp_c,
    adp=rio.adp_c,
    pi=rio.phosphate_c,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps14"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    bound: 0 * U,
}
