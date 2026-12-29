"""P18621, PMID 32669547. Mouse cell study PMC4478343 links reduced
Rpl17 to more shortened 5.8S. Borrow direction only in a conditional
human cohort. Represent the competition by a finite time to uL22
capture before further trimming of the 5' end. Assume 0.1/T effective
trimming with nuclease abundance buffered. Omit excised bases.
Both lengths still require uL22 and uL15 for this route. Merge after
incorporation, leaving 3' trimming to ERI1. Replace part of the initial
large-subunit coding sets with susceptible input. Borrow RPL31 import
and binding, uL15 insertion and 2/T shared access."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l06_rpl27a import nuclear, particle


class EndProtection(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    susceptible: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    access_rna = share(susceptible, capacity=ceiling * susceptible, grant=proportional)
    access_ul22 = share(imported, capacity=ceiling * imported, grant=proportional)
    trimming = parameter(0.1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(2 / (U * T), nonnegative=True)
    trim = flow(source=susceptible, target=short, rate=trimming * susceptible)
    bind = cycle(rate=capture * susceptible * imported,
                 per_cycle=[spend(1, susceptible), spend(1, imported), form(1, occupied)],
                 publish_extent=True)
    bind_short = cycle(rate=capture * short * imported,
                       per_cycle=[spend(1, short), spend(1, imported), form(1, occupied)],
                       publish_extent=True)
    join = cycle(rate=insertion * occupied * ul15,
                 per_cycle=[spend(1, occupied), spend(1, ul15), form(1, particle)])


protein = cell.stock(cytosol, "free_rpl17", U)
imported = cell.stock(nucleus, "free_rpl17", U)
message = cell.stock(cytosol, "rpl17_mrna", U)
engaged = cell.stock(cytosol, "rpl17_ribosomes", U)
susceptible = cell.stock(nucleus, "ul22_accessible_rrna", U)
short = cell.stock(nucleus, "short_5p_58s_rrna_set", U)
occupied = cell.stock(nucleus, "ul22_58s_rrna_set", U)
reaction = EndProtection(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    susceptible=susceptible,
    short=short,
    occupied=occupied,
    ul15=nuclear,
    particle=particle,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl17"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    susceptible: 0 * U,
    short: 0 * U,
    occupied: 0 * U,
}
