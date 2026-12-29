"""PMID 25450400. Human cell reporter data support reduced
ligand-induced TR beta activity with ASXL3 and association of ASXL3
with LSD1 and HP1 alpha. Locus recruitment was tested on LXR targets.
Test transfer to the positive TRE as an explicit hypothesis. Use
LSD1 released from CoREST and assume HP1 permissive. Resolve only
scaffold occupancy, with no inferred histone demethylation reaction.
One occupied TRE excludes both CBP and TRIP11 until dissociation.
At fixed T3-THRB vary ASXL3 for Mediator exchange and free LSD1
available to JADE2. Count FAD with each LSD1 and retain SUMO1,
T3 and RXR on the repressed receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_jade2 import lsd1
from runs.contributions.l10_thrb import marked
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free = cell.stock(nucleus, "available_asxl3", U)
pair = cell.stock(nucleus, "asxl3_lsd1_fad", U)
repressed = cell.stock(nucleus, "positive_tre_thrb_asxl3_lsd1", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("asxl3_lsd1_access"),
    # One policy for free ASXL3, taken by the LSD1 contact below and by
    # BAP1 core assembly (l06_bap1_core).
    Access(pool=free).named("available_asxl3_access"),
    # Match CBP capture 1/(U T) and 2 T residence for each contact.
    CapPartner(cap=free, partner=lsd1, occupied=pair, association=1 / (U * T)).named("asxl3_lsd1"),
    CapPartner(cap=marked, partner=pair, occupied=repressed,
               association=1 / (U * T)).named("asxl3_thrb"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, repressed)}
