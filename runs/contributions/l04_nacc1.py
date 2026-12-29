"""PMID 16033423. Neuronal-like culture experiments report
NAC1 contact with both HDAC3 and HDAC4 and HDAC-sensitive reporter
repression. Transfer contact to the shared active SMRT-HDAC3 pool
as an assumption. Select alternative contacts per NACC1 unit.
No catalytic assignment to HDAC4 or direct target gene inferred.

In a neuronal context vary NACC1 at fixed nuclear HDAC4 and active
HDAC3. Compare SAFB1 access, HDAC3 reset by PP4 and K27ac. Assume
the HDAC3 contact preserves catalytic activity but shields S424
until release. One NACC1 per occupied unit, one acetate per erased
mark, water buffered. Use existing turnover of free partners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_hdac4 as h, l07_safb as s
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class NaccContact(s.SafbRecruitment):
    source = "Assume 1/(U T) capture and 2 T dwell as for SAFB1 for either contact."


class NaccRemoval(s.SafbRemoval):
    source = "Retain the existing effective PP4 module K27ac erasure rate."


free, three, four = states = tuple(cell.stock(nucleus, k, U) for k in (
    "neuronal_nacc1", "nacc1_smrt_hdac3", "nacc1_hdac4",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("nacc1_access"),
    NaccContact(reader=h.pp.hdac3_p, free=free, bound=three).named("nacc1_hdac3"),
    NaccContact(reader=h.scaffold, free=free, bound=four).named("nacc1_hdac4"),
    NaccRemoval(enzyme=three, marked=acetylated, plain=unmarked, product=s.acetate),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
