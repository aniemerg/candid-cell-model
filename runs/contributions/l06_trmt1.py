"""Vary TRMT1 with fixed TRMT1L. Track G26-only and doubly modified
carriers separately until export. Each newly marked position costs two
SAM, so a double-marked carrier accounts for four transfers in total.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_dtd1 import free
from runs.contributions.l06_trmt1l import active as trmt1l, marked, processing
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_rtcb import joined, reaction
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AdjacentMethylation(Component):
    source = (
        "Reactome 99 R-HSA-6782416, PMID 39786990: Tyr tRNAs carry "
        "adjacent dimethylated guanosines made by distinct paralogs. "
        "Assume independent site access after ligation and low enzyme "
        "occupancy. Match l06_trmt1l 1/T rate at 4 U SAM and unit "
        "enzyme, 2/T access and RTCB export delays. Existing G27-only "
        "allocation also includes DTWD1. Other marks unresolved after "
        "G26 transfer. No inferred sequence of modification or effect "
        "on the catalytic efficiency of YARS1."
    )
    enzyme: Stock = reads_amount(U)
    paralog: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(first, capacity=ceiling * first, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * bare * donor,
                 per_cycle=[move(1, bare, first), move(2, donor, spent)], publish_extent=True)
    after_g27 = cycle(rate=activity * enzyme * second * donor,
                      per_cycle=[move(1, second, both), move(2, donor, spent)], publish_extent=True)
    after_g26 = cycle(rate=processing.activity * paralog * first * donor,
                      per_cycle=[move(1, first, both), move(2, donor, spent)], publish_extent=True)
    single_exit = flow(source=first, target=mature, rate=reaction.transport * first, publish_total=True)
    double_exit = flow(source=both, target=mature, rate=reaction.transport * both, publish_total=True)


active = cell.stock(nucleus, "active_trmt1", U)
first = cell.stock(nucleus, "tyr_trna_dimethyl_g26", U)
both = cell.stock(nucleus, "tyr_trna_dimethyl_g26_g27", U)
route = AdjacentMethylation(enzyme=active, paralog=trmt1l, bare=joined, first=first,
                           second=marked, both=both, donor=sam, spent=sah, mature=free)
supply = synthesis(active, 0 * U / T, source="Optional nuclear TRMT1 cohort.")
loss = degradation(active, 0.1 / T, source="Borrow TRMT1L lifetime 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, first: 0 * U, both: 0 * U}
