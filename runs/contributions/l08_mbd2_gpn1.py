"""Conditional MBD2-dependent nuclear retention of GPN1 (MBDin).

Q9HCN4/Q9UBB5, PMID 12588985. Imaging with elevated MBD2 showed
recruitment to methylated nuclear foci and reporters showed reduced
repression. Limit this scenario to accessible foci. Treat the mobile
GPN1 fraction as competent for both retention and cytosolic GPN3
assembly, a partition hypothesis. Do not infer a transcription rate
or direct action on histone marks from the reporter data.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_nurd_bridge import mbd2
from runs.contributions.l08_gpn3 import one
from runs.nuclear_inventory import cell, nucleus


class Mbd2Retention(Component):
    source = (
        "Assume fourfold faster nuclear exit than entry for predominantly "
        "cytosolic free GPN1. Borrow NuRD bridge 1 T capture at unit "
        "MBD2 and 2 T residence. One accessible MBD2 held outside new "
        "NuRD recruitment per GPN1. No catalytic turnover assigned to binding."
    )
    mobile: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    entry = parameter(0.25 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    enter = flow(source=mobile, target=inside, rate=entry * mobile)
    leave = flow(source=inside, target=mobile, rate=exit_rate * inside)
    bind = cycle(rate=capture * inside * reader,
                 per_cycle=[move(1, inside, retained), spend(1, reader)])
    detach = cycle(rate=release * retained,
                   per_cycle=[move(1, retained, inside), form(1, reader)])


inside = cell.stock(nucleus, "free_gpn1", U)
retained = cell.stock(nucleus, "mbd2_gpn1_foci", U)
route = Mbd2Retention(mobile=one, inside=inside, reader=mbd2, retained=retained)
parts: tuple[Component, ...] = (route,)
# Vary accessible MBD2 at equal monomer pulses. Compare new GPN1:GPN3
# assembly. Retained holds one of each protein, protected from free loss.
start: dict[Stock, Quantity] = {inside: 0 * U, retained: 0 * U}
