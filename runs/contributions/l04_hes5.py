"""Count zero, one and two HES5 encounters at the HES1 promoter.

Q5TA89 GO:0001227 and GO:0046983. Human Hep3B ChIP and expression
experiments (doi:10.1038/s41388-020-1198-3) support two promoter regions
and repression. Assume equivalent independent sites, with two ways to
bind first or to leave a double occupancy. Track preformed dimer units.
Each occupied site removes half the modeled promoter weight. Borrow
association and release scales from NKX2-8. No cell identity inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.nuclear_inventory import cell, nucleus


class HesOccupancy(Component):
    source = "Q5TA89. Closed dimer pulse with two equivalent binding opportunities."
    free: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    exchange = share(one, capacity=ceiling * one, grant=proportional)
    first = cycle(
        rate=association * free * empty * 2,
        per_cycle=[spend(1, free), spend(1, empty), form(1, one)],
    )
    second = cycle(
        rate=association * free * one,
        per_cycle=[spend(1, free), spend(1, one), form(1, two)],
    )
    lose_one = cycle(
        rate=release * two * 2,
        per_cycle=[spend(1, two), form(1, one), form(1, free)],
    )
    lose_last = cycle(
        rate=release * one,
        per_cycle=[spend(1, one), form(1, empty), form(1, free)],
    )


class HesResponse(Component):
    source = "Assume global chromatin gates output of the remaining HES1 site weight."
    empty: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(
        source=external("implicit_nucleotides"), target=rna,
        rate=ac.elongation.turnover * productive * ac.recruitable.of(empty + one / 2, opened, closed)
        / (actb + aldh2 + 1 * U), publish_total=True,
    )


free = cell.stock(nucleus, "available_hes5_dimers", U)
empty = cell.stock(nucleus, "hes1_vacant", U)
one = cell.stock(nucleus, "hes1_single_hes5", U)
two = cell.stock(nucleus, "hes1_double_hes5", U)
rna = cell.stock(nucleus, "hes1_rna", U)
parts: tuple[Component, ...] = (
    HesOccupancy(free=free, empty=empty, one=one, two=two),
    HesResponse(
        empty=empty, one=one, opened=ac.opened, closed=ac.closed, productive=ac.productive,
        actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna,
    ),
)
# Optional dimers and a 0.1% background locus share.
start: dict[Stock, Quantity] = {free: 0 * U, empty: 0.001 * U, one: 0 * U, two: 0 * U, rna: 0 * U}
