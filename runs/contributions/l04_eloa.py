"""PMID 23828199 links maximal mammalian p21 induction to ELOA.
PMC7948453 cautions against inferring global elongation acceleration.
Represent only a supplied cohort of already initiated CDKN1A RNAs
with transient pausing, independent of ongoing promoter initiation.
Assume the ABC complex from l04_elob can resolve this delay. Polymerase
carried with each nascent RNA is buffered outside the free pool.

Replace an input of mature CDKN1A with equal paused units. Compare
initial free ELOA at fixed ELOB/C for ribosome engagement, nuclear
p21 and FEM1A client tagging. Count each RNA once in paused, held,
mature and inactive. Each held RNA withholds one A and one mobile
B/C pair. Fold processing and export into completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_elob as e, l07_noc2l as p
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class P21Pause(Component):
    source = (
        "Assume 4 T unassisted delay. Borrow Elongin exchange capture "
        "at 1 U and 1 T processing for the assisted path. No measured rates."
    )
    paused: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    background = parameter(0.25 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / T, nonnegative=True)
    basal = flow(source=paused, target=mature, rate=background * paused)
    bind = cycle(rate=capture * paused * factor,
                 per_cycle=[spend(1, paused), spend(1, factor), form(1, held)])
    resolve = cycle(rate=finish * held,
                    per_cycle=[spend(1, held), form(1, factor), form(1, mature)], publish_extent=True)


paused = cell.stock(nucleus, "paused_cdkn1a_rna", U)
held = cell.stock(nucleus, "cdkn1a_rna_elongin_abc", U)
parts: tuple[Component, ...] = (
    Access(pool=e.assembled).named("elongin_abc_access"),
    Access(pool=paused).named("cdkn1a_pause_access"),
    P21Pause(paused=paused, factor=e.assembled, held=held, mature=p.message),
)
start: dict[Stock, Quantity] = {paused: 0 * U, held: 0 * U}
