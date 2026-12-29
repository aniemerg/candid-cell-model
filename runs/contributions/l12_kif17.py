"""Q9P2E2. PMID 26182404 supports delivery of surface D1 receptor
to primary cilia involving IFT-B, KIF17 and RAB23. Model a finite
IFT57-containing slot and the ciliary dimer delivered by TNPO1.
Treat RAB23-GTP as permissive, without claiming direct binding or
obligate tripartite transport. Count one receptor per transit unit.

Vary imported KIF17 at matched surface DRD1 and compare dopamine
access to the extraciliary Golf response and competing IFT launch.
Count transit toward receptor, motor and IFT-B totals. Return both
capacities on arrival. Retain receptor in cilium through this pulse.
Local signaling and ciliary exit are unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnajc14 import surface
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_tnpo1 import ciliary
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorEntry(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    trip: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow train assembly scale and APBA1 effective ATP per trip.
    # Assume 1 U half-response to persistent RAB23-GTP occupancy.
    capture = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    launch = cycle(rate=capture * receptor * motor * slot * rab / (1 * U + rab),
                   per_cycle=[move(1, receptor, trip), spend(1, slot), spend(1, motor)])
    arrive = cycle(rate=travel * trip * atp, publish_extent=True,
                   per_cycle=[move(1, trip, delivered), form(1, motor), form(1, slot),
                              move(1, atp, adp), form(1, pi)])


rab = cell.stock(cytosol, "basal_rab23_gtp", U)
trip = cell.stock(cilium, "drd1_kif17_iftb", U)
delivered = cell.stock(cilium, "ciliary_drd1", U)
parts: tuple[Component, ...] = (
    ReceptorEntry(receptor=surface, motor=ciliary, slot=slots, rab=rab, trip=trip,
                  delivered=delivered, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rab, trip, delivered)}
