"""R-HSA-5096488 and PMID 23897426 support NML sequestration
by RNA. Human and mouse cells (PMID 27149924) link RRP8 to 28S
m1A and large-subunit assembly. Resolve a productive binding window
on an A4220-modified subset. This modeling order is not a chemical
dependence on m6A. Existing joint entry paths retain unresolved m1A
states. No second turnover on RNA already in the uL29 pool.
This uses free RRP8, distinct from nascent RNA competition at the
existing preassembled eNoSC scaffold.

Compare matched RRP8 and SUV39H1 pulses with and without processed
RNA for scaffold formation, SAH and uL29 use. Each held unit reserves
one RRP8 until dissociation or transfer. One SAM yields one SAH
and one additional RNA methyl group. Track modified RNA through
uL29 loading extent, after which the mark is implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_rrp8 as nml, l05_rpl35 as assembly
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NmlTransfer(Component):
    source = "Borrow 1 T transfer at 4 U SAM from ZCCHC4 and 2/(U T) uL29 loading."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    write = cycle(rate=activity * donor * held,
                  per_cycle=[move(1, held, marked), form(1, enzyme), move(1, donor, spent)],
                  publish_extent=True)
    load = cycle(rate=binding * marked * protein,
                 per_cycle=[move(1, marked, loaded), spend(1, protein)], publish_extent=True)


held = cell.stock(nucleus, "rrp8_28s_m6a4220", U)
marked = cell.stock(nucleus, "processed_28s_m6a4220_m1a", U)
parts: tuple[Component, ...] = (
    # Borrow generic RNA capture of 2/(U T) and release of 0.5/T.
    CapPartner(cap=assembly.methyl.marked, partner=nml.free, occupied=held).named("rrp8_28s_capture"),
    Access(pool=held).named("rrp8_rna_access"),
    NmlTransfer(held=held, enzyme=nml.free, donor=assembly.methyl.sam, spent=assembly.methyl.sah,
                marked=marked, protein=assembly.free, loaded=assembly.loaded),
)
start: dict[Stock, Quantity] = {held: 0 * U, marked: 0 * U}
