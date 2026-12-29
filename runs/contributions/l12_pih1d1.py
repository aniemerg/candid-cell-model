"""Reactome R-HSA-9969859 canonical partner choice. PMID 30033218
resolves the stable RPAP3 isoform 1 and PIH1D1 interaction. Exclude
the weaker alternative isoform and preassembled PAQosome cohort.
Use free chain pulses instead of seeding l12_ruvbl.adaptor directly.

With fixed free RPAP3, compare RUVBL ring capture and downstream HSP90
tethering at limiting PIH1D1. Count one of each chain across the free
pair, single ring and HSP90-tethered ring, in addition to loose chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_ruvbl import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorPairing(Component):
    source = __doc__
    rpap3: Stock = reads_amount(U)
    pih1d1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    # Match unit encounter scale of l02_r2tp_hsp90. Assume tight
    # pairs last ten RUVBL visits. No measured dissociation rate.
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    bind = cycle(rate=association * rpap3 * pih1d1,
                 per_cycle=[move(1, rpap3, pair), spend(1, pih1d1)], publish_extent=True)
    split = cycle(rate=release * pair, per_cycle=[move(1, pair, rpap3), form(1, pih1d1)])


rpap3 = cell.stock(cytosol, "free_rpap3_isoform_1", U)
pih1d1 = cell.stock(cytosol, "free_pih1d1", U)
parts: tuple[Component, ...] = (AdaptorPairing(rpap3=rpap3, pih1d1=pih1d1, pair=adaptor),)
start: dict[Stock, Quantity] = {rpap3: 0 * U, pih1d1: 0 * U}
