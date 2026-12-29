"""R-HSA-9759516, PMID 10320525. The optional CDH11-2 message
retains the miR-200c target region. Its product lacks the canonical
cytoplasmic tail and part of the membrane span. Keep a distinct
precursor with no assumed catenin recruitment or delivery. Use the
same effective initiation, completion, decay, guide kinetics and 20 T
precursor lifetime as canonical CDH11. No length correction. Loaded
AGO2 supply, turnover and allocation remain with the canonical route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l06_cdh11 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class VariantCapture(Component):
    source = __doc__
    message: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    retirement = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    templates = share(message, capacity=ceiling * message, grant=proportional)
    outcomes = share(bound, capacity=ceiling * bound, grant=proportional)
    engage = cycle(rate=binding * message * loaded,
                   per_cycle=[move(1, loaded, bound), spend(1, message)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, loaded), form(1, message)])
    silence = cycle(rate=retirement * bound,
                    per_cycle=[move(1, bound, loaded), form(1, inactive)], publish_extent=True)


message = cell.stock(cytosol, "cdh11v_mrna", U)
bound = cell.stock(cytosol, "cdh11v_ago2_mir200c", U)
inactive = cell.stock(cytosol, "cdh11v_inactive_mrna", U)
engaged = cell.stock(cytosol, "cdh11v_ribosomes", U)
precursor = cell.stock(cytosol, "cdh11v_precursor", U)
parts: tuple[Component, ...] = (
    VariantCapture(message=message, loaded=loaded, bound=bound, inactive=inactive),
    tr.MessageDecay(message=message, inactive=inactive).named("cdh11v_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_cdh11v"),
    degradation(precursor, 0.05 / T, source="Assume 20 T mean lifetime as for canonical CDH11."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, bound, inactive, engaged, precursor)}
