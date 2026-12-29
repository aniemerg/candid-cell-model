"""P12081 RHEA:17313. The 8 µM histidine and 0.872 µM tRNA
apparent Km values (PMID 29235198, human HARS aminoacylation)
describe the upstream charging reaction already in l06_hars1. Do
not apply them to eEF1A. Reuse its charged product and the Trp
delivery model (R-HSA-156908), borrowing 2/(U T) capture and
selection and 0.2/T dissociation. Assume a distinct His-limited
80S cohort moved from free capacity, separate from the pooled Q
reporter. Advance to shared eEF2 with one His incorporated per
extent, one bound GDP returned and one acceptor recycled."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l06_hars1 import free, charged
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import ready
from runs.contributions.l10_nak import phosphate_c


class HistidineDelivery(Component):
    source = __doc__
    bound: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * charged * loaded,
                 per_cycle=[move(1, charged, bound), spend(1, loaded)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, charged), form(1, loaded)])
    advance = cycle(rate=delivery * bound * waiting,
                    per_cycle=[move(1, waiting, ready), move(1, bound, free),
                               form(1, inactive), form(1, phosphate)], publish_extent=True)


bound = cell.stock(cytosol, "eef1a1_gtp_his_trna", U)
waiting = cell.stock(cytosol, "histidine_waiting_80s", U)
reaction = HistidineDelivery(
    bound=bound,
    waiting=waiting,
    free=free,
    charged=charged,
    loaded=loaded,
    inactive=inactive,
    ready=ready,
    phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    bound: 0 * U,
    waiting: 0 * U,
}
