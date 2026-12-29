"""PMID 11331295. Human extract evidence supports SPF30 at
tri-snRNP docking. JBC 2008, Splicing Factor SPF30 Bridges an
Interaction between the Prespliceosome Protein U2AF35 and Tri-small
Nuclear Ribonucleoprotein Protein hPrp3, reports SmD3 tail contacts.
Assume one exchangeable SPF30 per complete tri-particle, pooling the
available Tudor contacts without inferring exclusive SmD3 binding.

Resolve a supplemental SPF30 contribution alongside the original
buffered SART1 route. Keep A complex as read-only demand. SPF30
returns at docking, with SART1 held until abort or commitment.
Compare SPF30 amounts for particles left to PRP28 and PRP4K demand.
Count one SPF30 plus one U4, U5 and U6 through the held state.
The U4 and U5 rings already include their SmD3 copies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as major
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Spf30Docking(Component):
    source = "Assume 2/T at unit SART1 and combined A, twice the unresolvable background encounter."
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    sart1: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    capture = parameter(2 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * held * sart1 * (first + second),
                 per_cycle=[move(1, held, loose), spend(1, sart1), form(1, factor)], publish_extent=True)


factor = cell.stock(nucleus, "available_smndc1", U)
held = cell.stock(nucleus, "spf30_tri_snrnp", U)
parts: tuple[Component, ...] = (
    # Borrow TSSC4 2/(U T) capture and 2 T residence.
    CapPartner(cap=major.tri, partner=factor, occupied=held).named("spf30_tri_binding"),
    Access(pool=held).named("spf30_tri_access"),
    Access(pool=major.sart1).named("sart1_docking_access"),
    Spf30Docking(held=held, factor=factor, sart1=major.sart1, first=major.prespliceosome.actb_a,
                 second=major.prespliceosome.aldh2_a, loose=major.loose),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
