"""PMID 38570683. Human pre-termination structures suggest
INTS10:13:14:15 assists opening the DSIF clamp. Model accelerated
release from committed INTAC after PP2A reset. Basal termination
remains available. Assume rapid recruitment of the intact tail,
one of each subunit, and recovery of the whole module at release.
No extra ATP or phosphate debit. Compare INTS15 at matched trimer
and INTAC for U1 capture and available Pol II. Count one Pol II,
one INTAC and one tail in the occupied stage. Both exits count
the same aborted RNA equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ints6 as pause, l04_ints10 as supply
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ClampOpening(Component):
    source = "Assume 1 T unit encounter and twice basal 1/T release with tail present."
    substrate: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    intac: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    aborted: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    dock = cycle(rate=capture * substrate * tail,
                 per_cycle=[move(1, substrate, held), spend(1, tail)])
    terminate = cycle(rate=release * held,
                      per_cycle=[move(1, held, polymerase), form(1, intac), form(1, aborted), form(1, tail)],
                      publish_extent=True)


ints15 = cell.stock(nucleus, "available_ints15", U)
tail = cell.stock(nucleus, "ints10_13_14_15", U)
held = cell.stock(nucleus, "tail_intac_pretermination", U)
parts: tuple[Component, ...] = (
    Access(pool=tail).named("intac_tail_access"),
    Access(pool=pause.committed).named("intac_committed_access"),
    # Borrow INTS10 assembly 2/(U T) and 2 T residence.
    CapPartner(cap=supply.trimer, partner=ints15, occupied=tail).named("intac_tail_assembly"),
    ClampOpening(substrate=pause.committed, tail=tail, held=held, intac=pause.assembled,
                 polymerase=pause.pol.free, aborted=pause.aborted),
)
start: dict[Stock, Quantity] = {ints15: 0 * U, tail: 0 * U, held: 0 * U}
