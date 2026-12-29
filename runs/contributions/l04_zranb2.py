"""O95218, PMID 17805964. Extrapolate the mouse ZNF265-1
SMN2 reporter direction to a conditional human nuclear ZRANB2
cohort. Assume commitment to exon 7 skipping competes with both
TRA2B inclusion routes. No direct displacement inferred. As in
the baseline splice choice, pool export with completion.

Compare matched SMN2 precursor and TRA2B across ZRANB2 pulses
for full-length SMN joining GEMIN2 and skipped-template ribosome
use. Include held precursor in total RNA and free plus bound
in the ZRANB2 inventory.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_rbmx as smn
from runs.contributions.l04_luc7l3 import LucChoice
from runs.nuclear_inventory import cell, nucleus


class SmnExclusion(LucChoice):
    source = "Assume 1 T unit-factor capture and 1 T completion for the reporter-sensitive route."


free = cell.stock(nucleus, "available_zranb2", U)
held = cell.stock(nucleus, "smn2_zranb2", U)
parts: tuple[Component, ...] = (
    SmnExclusion(factor=free, precursor=smn.pre, held=held, product=smn.skipped),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
