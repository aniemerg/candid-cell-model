"""Hepatic G6PC1 and FBP1 compete for a common TCF19 and NuRD pulse.

R-HSA-9944712 and PMID 29042441. Use the HepG2 G6PC promoter
observation only for a conditional hepatic G6PC1 cohort. No islet
G6PC2 response assumed. Reuse the MBD3-GATAD2A/CHD4 choice and
H3K4me3 recognition approximation of l07_tcf19. Each occupied
footprint retains a mark and a TCF19. Only the final contact holds
one intact NuRD and continues K27 removal.

At 0.001 U G6PC1 sites and limiting TCF19 compare absent and equal
FBP1 sites. Supply 0.1 U/T through l11_g6pc1.supply and follow ER
glucose-6-phosphate hydrolysis and luminal phosphate. Effective supply
includes rapid message processing and ER insertion. No additional
translation, copy conversion or new enzyme lifetime. Baseline stays
off in cells lacking the hepatic input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import Deacetylation
from runs.contributions import l07_tcf19 as h, l11_g6pc1 as er
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class G6pcSupply(h.FbpSupply):
    source = "PMID 29042441. Assume FBP1-like exclusion and 0.0001 U insensitive weight."


vacant, held, bound = (
    cell.stock(nucleus, "g6pc1_" + key, U)
    for key in ("vacant", "tcf19_k4me3", "tcf19_k4me3_nurd")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, held, bound)}
parts: tuple[Component, ...] = (
    h.HepaticReader(reader=h.factor, free=vacant, mark=h.me3, occupied=held).named("g6pc1_reader"),
    h.HepaticContact(reader=h.assembled, free=held, bound=bound).named("g6pc1_nurd"),
    # OPEN DECISION, see l11_g6pc1: the effective supply this replaced is out of the cell, so
    # G6pcSupply(supply=er.supply.produce, free=vacant, occupied=held, blocked=bound) is too.
    Deacetylation(catalyst=bound, substrate=acetylated, recovered=unmarked).named("g6pc1_nurd_erase"),
    RemodelerAccess(pool=held).named("g6pc1_tcf19_access"),
)
