"""PMIDs 8261509 and 22365833. SC35 contacts U1-70K and
U2AF35. Model a transient bridge on a subset of initial U2AF
engagements as an alternative to independent U1 sampling.
Borrow free U1 directly and apply only the vacant-site signal
from l04_u1 to avoid moving an already counted recognition.
No extra RNA conversion. At fixed free U2AF compare SRSF2 pulses
for ACTB versus ALDH2 SF1 delivery and U1 availability. Count
each bridge once in U1, SRSF2 and U2AF pools. U1 and SC35 return
together after either abort or SF1 capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_early_commitment as early
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SrBridge(Component):
    source = "Borrow U1 4/T exchange and SF1 4/(U T) capture. Assume 1 T bridge assembly at unit inputs."
    sr: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sf1: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(4 / T, nonnegative=True)
    transfer = parameter(4 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * initial * sr * u1 * early.u1.vacant.of(precursor, occupied),
                 per_cycle=[move(1, initial, bound), spend(1, sr), spend(1, u1)])
    abort = cycle(rate=off * bound,
                  per_cycle=[move(1, bound, initial), form(1, sr), form(1, u1)])
    handoff = cycle(rate=transfer * bound * sf1,
                    per_cycle=[move(1, bound, committed), spend(1, sf1), form(1, sr), form(1, u1)],
                    publish_extent=True)


free = cell.stock(nucleus, "available_srsf2", U)
parts: tuple[Component, ...] = (Access(pool=free).named("srsf2_access"),)
start: dict[Stock, Quantity] = {free: 0 * U}
for label, initial, precursor, occupied, committed in (
    ("actb", early.actb_initial, early.af.tx.actb.precursor, early.u1.actb_u1, early.actb),
    ("aldh2", early.aldh2_initial, early.af.tx.aldh2.precursor, early.u1.aldh2_u1, early.aldh2),
):
    bound = cell.stock(nucleus, label + "_u1_srsf2_u2af", U)
    parts += (
        Access(pool=bound, ceiling=8 / T).named(label + "_bridge_access"),
        SrBridge(sr=free, u1=early.u1.free_u1, initial=initial, precursor=precursor,
                 occupied=occupied, bound=bound, sf1=early.sf1, committed=committed).named(label + "_sr_bridge"),
    )
    start[bound] = 0 * U
