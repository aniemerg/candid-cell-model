"""PMID 40624043 supports NXF3:NXT2 in human testis. PMID
11545741 supports CRM1-dependent NXF3 shuttling. Assume this
partner choice preserves shuttling. Borrow 2:2 assembly, one
CRM1 and one Ran-GTP per trip and all delays from the NXT1
route. Cargo specificity and relative affinity remain unknown.

At equal NXF3 and NXT1 compare supplied NXT2 with and without
competing NXF1. Follow CRM1 occupancy and CFAP61 delivery. Count
one NXT2 per pair and two per carrier on either side of the pore.
No extra RNA export credited for protein shuttling.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_nxf3 as shuttle, l04_nxt2 as testis
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TestisShuttle(shuttle.Nxf3Shuttle):
    source = "Assume identical rates for NXT2 and NXT1 partners of NXF3 in the testis pulse."


pair = cell.stock(nucleus, "nxf3_nxt2", U)
carrier = cell.stock(nucleus, "paired_nxf3_nxt2", U)
arrived = cell.stock(cytosol, "nxf3_nxt2_xpo1_ran", U)
parts: tuple[Component, ...] = (
    Access(pool=shuttle.free).named("nxf3_partner_access"),
    Access(pool=testis.free).named("nxt2_partner_access"),
    Access(pool=pair).named("nxf3_nxt2_pair_access"),
    Access(pool=carrier).named("nxf3_nxt2_carrier_access"),
    CapPartner(cap=shuttle.free, partner=testis.free, occupied=pair,
               association=1 / (U * T), dissociation=0.25 / T).named("nxf3_nxt2_pairing"),
    shuttle.family.Nxf2Assembly(pair=pair, carrier=carrier).named("nxf3_nxt2_assembly"),
    TestisShuttle(carrier=carrier, receptor=shuttle.pore.xpo1, ran=shuttle.pore.ran_gtp,
                  arrived=arrived, ranbp2=shuttle.pore.ranbp2, stripped=shuttle.pore.stripped),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, carrier, arrived)}
