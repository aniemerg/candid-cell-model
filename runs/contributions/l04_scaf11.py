"""PMID 9447963. Sip1 contacts SC35, U1-70K and U2AF65 and
supports A complex assembly in human nuclear extracts. Represent a
supplemental SCAF11-stabilized branch on each existing SC35 bridge.
Assume the contact protects against abort until dissociation or SF1
handoff. No assertion of a fixed interaction order in cells.

Compare ACTB and ALDH2 inputs at different SCAF11 availability for
U1 occupancy and SF1 commitment. Count one U1, U2AF, SRSF2 and
SCAF11 per assisted state. Preserve U2AF on the receiving complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_srsf2 as sc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SipHandoff(Component):
    source = "Match unassisted bridge 4/(U T) SF1 recruitment. Assume no change in SF1 affinity."
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    sr: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    sf1: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    transfer = parameter(4 / (U * T), nonnegative=True)
    deliver = cycle(rate=transfer * held * sf1,
                    per_cycle=[move(1, held, committed), spend(1, sf1), form(1, factor),
                               form(1, sr), form(1, u1)], publish_extent=True)


free = cell.stock(nucleus, "available_scaf11", U)
parts: tuple[Component, ...] = (Access(pool=free, ceiling=8 / T).named("scaf11_access"),)
start: dict[Stock, Quantity] = {free: 0 * U}
for bridge in sc.parts:
    if not isinstance(bridge, sc.SrBridge):
        continue
    label = bridge.bound.key.split(".")[-1]
    held = cell.stock(nucleus, "scaf11_" + label, U)
    # Assume capture competitive with 4/T abort at unit factor and 0.5 T residence.
    parts += (
        Access(pool=held, ceiling=8 / T).named("scaf11_access_" + label),
        CapPartner(cap=bridge.bound, partner=free, occupied=held,
                   association=4 / (U * T), dissociation=2 / T).named("scaf11_capture_" + label),
        SipHandoff(held=held, factor=free, sr=bridge.sr, u1=bridge.u1, sf1=bridge.sf1,
                   committed=bridge.committed).named("scaf11_delivery_" + label),
    )
    start[held] = 0 * U
