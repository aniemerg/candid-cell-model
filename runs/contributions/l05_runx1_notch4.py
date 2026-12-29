"""R-HSA-9604703, PMID 29101237. Human hematopoietic cell binding
and expression data support negative regulation. Use l05_sirt6.marked
as transcription-competent NOTCH4 sites with SIRT6 absent for the
megakaryocytic comparison. Assume occupancy of the effective gene
unit excludes output, with no inference that RUNX1 changes H3K9ac.
Assume permissive CBF beta, 1 T import and 2 T promoter residence
at the l07_jup encounter scale. Borrow free nuclear factor lifetime
of 10 T. Count bound RUNX1 and retained promoter once each. Compare
NOTCH4 translation at matched starting RUNX1 message across differing
miR-17 guide availability."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions.l06_runx1 import product
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_sirt6 import marked


class RunxOccupancy(Component):
    source = __doc__
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    promoter_access = share(marked, capacity=ceiling * marked, grant=proportional)
    factor_access = share(factor, capacity=ceiling * factor, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=product, target=factor, rate=transit * product)
    bind = cycle(rate=binding * factor * marked,
                 per_cycle=[spend(1, marked), spend(1, factor), form(1, occupied)], publish_extent=True)
    release = cycle(rate=escape * occupied,
                    per_cycle=[spend(1, occupied), form(1, marked), form(1, factor)])


factor = cell.stock(nucleus, "free_runx1", U)
occupied = cell.stock(nucleus, "runx1_notch4", U)
reaction = RunxOccupancy(
    factor=factor,
    occupied=occupied,
    product=product,
    marked=marked,
)
# Free RUNX1 is drawn by this element, by its own loss and by the TJP1
# element of l04b_tjp1_runx1, so its one policy sits here with the
# declaration.
parts: tuple[Component, ...] = (
    reaction, degradation(factor, 0.1 / T, source=__doc__),
    Access(pool=factor).named("free_runx1_access"),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U,
    occupied: 0 * U,
}
