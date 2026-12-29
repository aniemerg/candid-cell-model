"""PMID 9256431 and PMC16351. TR coactivation and T3-associated
Trip230 redistribution in cultured cells motivate nuclear entry
from the unanchored golgin pool. Interpret one accessible GRAB
equivalent as one mobile TRIP11. Pool associated modification and
transport without assigning a kinase. Use free T3 as signal only.
Model coactivation as an alternative handoff to MED1 on the
existing positive TRE. This handoff is assumed, not evidence for
direct TRIP11:MED1 binding. Assume low RB interference.

Compare mobile TRIP11 at matched nuclear T3 and premarked THRB
for ARF1 anchoring and MED1 scaffold delivery. Include the complex
in both TRIP11 and SUMO1-T3-THRB totals. Only detached TRIP11
shuttles. The existing Mediator exchange returns marked receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_thrb_med1 as med, l11_trip11 as golgi
from runs.contributions.l04_tacc1 import alpha
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TripTransit(Component):
    source = "Assume T3 half-response 1 U and maximal 1/T exchange as for mobile THRB."
    free: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=free, target=nuclear, rate=transit * free * signal / (1 * U + signal))
    leave = flow(source=nuclear, target=free, rate=transit * nuclear)


class TripExchange(Component):
    source = "Borrow CBP-to-MED1 encounter rate for release of TRIP11."
    occupied: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    exchange = cycle(rate=association * occupied * core,
                     per_cycle=[move(1, occupied, held), spend(1, core), form(1, released)])


nuclear = cell.stock(nucleus, "available_trip230", U)
held = cell.stock(nucleus, "positive_tre_thrb_trip230", U)
parts: tuple[Component, ...] = (
    Access(pool=golgi.free).named("mobile_trip11_access"),
    Access(pool=nuclear).named("nuclear_trip230_access"),
    Access(pool=med.receptor.marked).named("thrb_coactivator_access"),
    Access(pool=held).named("trip230_thrb_access"),
    TripTransit(free=golgi.free, nuclear=nuclear, signal=alpha.t3),
    CapPartner(cap=med.receptor.marked, partner=nuclear, occupied=held,
               association=1 / (U * T)).named("trip230_thrb"),
    TripExchange(occupied=held, released=nuclear, core=med.pic.med.core, held=med.held),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U, held: 0 * U}
