"""P41134. ID1 partitions free nuclear CLOCK and BMAL1 with E47.

PMID 20861012 reports ID1 interactions with both partners in a
mammalian two-hybrid assay. The localization result was for ID2.
Assume only mutually exclusive binding of soluble nuclear chains.
No ID1-dependent transport, direct PER repression or disassembly
of existing DNA-bound CLOCK complexes.

At fixed free CLOCK and BMAL1 vary ID1 template production via the
SMAD-responsive locus. Compare CLOCK pairing and PER transcription
with E47 availability for CDH1. Count one ID1 per mixed pair, with
supply and free loss retained in l04_smad9_id1. Imported preformed
CLOCK-BMAL1 bypasses this competition until separation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_arntl import arntl, clock
from runs.contributions.l07_e47 import Id1Capture, inhibitor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class IdClockContact(Id1Capture):
    source = "Assume E47 exchange scales for both partners, 1/(U T) capture and 2 T residence."


held_clock = cell.stock(nucleus, "id1_clock", U)
held_bmal = cell.stock(nucleus, "id1_bmal1", U)
parts: tuple[Component, ...] = (
    IdClockContact(scaffold=clock, partner=inhibitor, assembled=held_clock).named("id1_clock_pair"),
    IdClockContact(scaffold=arntl, partner=inhibitor, assembled=held_bmal).named("id1_bmal1_pair"),
    RemodelerAccess(pool=clock).named("nuclear_clock_access"),
)
start: dict[Stock, Quantity] = {held_clock: 0 * U, held_bmal: 0 * U}
