"""CPX-2436 infers a 2:2 carrier. PMID 11545741 shows CRM1
dependence of human NXF3 shuttling and tethered reporter export.
Track only the shuttling protein. Assume one accessible export
signal per tetramer and rapid nuclear return after stripping.
Compare optional NXF3 pulses at fixed NXT1 for TAP allocation
and PHAX-dependent U1 delivery. Each arrived complex holds two
NXT1 and two NXF3 plus one CRM1 and Ran-GTP until stripping.
Use the existing Ran hydrolysis and CRM1 recovery route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount, spend
from runs.contributions import l04_nxf2 as family, l08_cby1 as pore
from runs.contributions.l08_assembly import nxt1
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Nxf3Shuttle(Component):
    source = "Assume NXF2 assembly kinetics and Chibby CRM1 transit and RanBP2 stripping rates."
    carrier: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    transit = cycle(rate=pore.route.transit * carrier * receptor * ran,
                    per_cycle=[move(1, carrier, arrived), spend(1, receptor), spend(1, ran)])
    release = cycle(rate=pore.route.stripping * ranbp2 * arrived,
                    per_cycle=[move(1, arrived, carrier), form(1, stripped)], publish_extent=True)


free, pair, carrier = (
    cell.stock(nucleus, key, U) for key in ("free_nxf3", "nxf3_nxt1", "nxf3_carrier")
)
arrived = cell.stock(cytosol, "nxf3_nxt1_xpo1_ran", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("nxf3_pair_access"),
    Access(pool=carrier).named("nxf3_carrier_access"),
    CapPartner(cap=free, partner=nxt1, occupied=pair, association=1 / (U * T),
               dissociation=0.25 / T).named("nxf3_pairing"),
    family.Nxf2Assembly(pair=pair, carrier=carrier).named("nxf3_assembly"),
    Nxf3Shuttle(carrier=carrier, receptor=pore.xpo1, ran=pore.ran_gtp,
                arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, carrier, arrived)}
