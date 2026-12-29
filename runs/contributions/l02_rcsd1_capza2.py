"""UPB-P47755-Q6JBY9. CapZIP (RCSD1) also holds the CAPZA2:CAPZB
dimer, and MK2 releases it.

PMID 15850461 (human cell lines and purified kinases): CapZIP
associates with CapZ, is phosphorylated by stress-activated kinases
including MAPKAP-K2, and cell stress dissociates it from CapZ. CapZ
is an obligate alpha:beta pair and the record names CAPZA2 as a
partner, so the hold that l12_rcsd1 gives the CAPZA1:CAPZB dimer is
repeated on the CAPZA2:CAPZB dimer of l12_capza2. Equal affinity for
the two alpha forms is assumed. No preference is reported.

A held CAPZA2 dimer cannot take a vacant barbed end or be held by
CRACD, so open ends last longer for elongation, and the two alpha
dimers now compete for one mobile CapZIP pool. Active MK2 marks the
held CapZIP, returning the dimer to capping and spending one ATP.
The marked CapZIP joins the rcsd1_ps179 pool of l12_rcsd1 and does
not rebind during the pulse. Hepatocyte CAPZA2 7.39e5 copies per
cell (PMID 35579278, EV2 Tab3 row 4381) and half-lives 74.364 and
76.958 h (PMID 29449567, Data 2 row 662) are whole-cell values and
set no U or loss here. Nothing happens without mobile CapZIP and
free CAPZA2, both absent by default.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_brf1_mk2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_capza2 import dimer
from runs.contributions.l12_rcsd1 import CapZipBinding, CapZipRelease, free, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaTwoHold(CapZipBinding):
    source = (
        "PMID 15850461. One CapZIP per soluble CAPZA2:CAPZB, with "
        "the 1/(U T) capture and 0.5/T escape l12_rcsd1 assumes for "
        "the CAPZA1 dimer. Only soluble dimer is bound."
    )


class AlphaTwoRelease(CapZipRelease):
    source = (
        "PMID 15850461 stress-induced dissociation. Same assumed "
        "1 T transfer at 1 U ATP and active MK2 as l12_rcsd1. One "
        "ATP to ADP per release. The kinase is retained."
    )


held = cell.stock(cytosol, "rcsd1_capza2_capzb", U)
parts: tuple[Component, ...] = (
    AlphaTwoHold(receptor=free, sites=dimer, occupied=held).named("l02_rcsd1_capza2_hold"),
    Access(pool=held).named("l02_rcsd1_capza2_access"),
    AlphaTwoRelease(kinase=active, occupied=held, cap=dimer, product=marked,
                    atp=atp_c, adp=adp_c).named("l02_rcsd1_capza2_release"),
)
# Held contains one CapZIP and one of each CapZ chain.
start: dict[Stock, Quantity] = {held: 0 * U}
