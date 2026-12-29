"""R-HSA-5218952. Symmetric H3R2 methylation competes for R2me1.

PMID 22231400, human histone interaction profiling and WDR5 structure.
Select PRMT5:WDR77 for dimethylation. PMID 22241471 found human PRMT7
monomethylation only, so do not make it a symmetric writer. Borrow
the competent nuclear CDK4-bound pool and common mono intermediate.

R2me2s tails are excluded from RBBP7 capture but can retain free WDR5.
Allow WDR5 release from CHD8 into this competition. Do not equate
WDR5 binding with intact MLL1 recruitment. Count one K4me0 position
and two arginine methyls per symmetric tail including reader-bound.
At matched SAM, vary PRMT5 activity for PRMT6 substrate availability,
RBBP7 loading, and WDR5 return to WRAD via CHD8.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_h3r8 import R8Writing, active
from runs.contributions.l07_kmt2a import me0, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt6 import mono
from runs.contributions.l07_wdr5 import bound, chd8
from runs.nuclear_inventory import cell, nucleus


class R2Symmetric(R8Writing):
    source = "PMID 22231400. Borrow H3R8 0.25/(U² T) for each transfer."


class WdrContact(BAF45Binding):
    source = "Assume equal 1/(U T) capture and 2 T residence to isolate partner competition."


symmetric = cell.stock(nucleus, "h3r2me2s_k4me0", U)
wdr5 = cell.stock(nucleus, "free_wdr5", U)
held = cell.stock(nucleus, "wdr5_h3r2me2s_k4me0", U)
parts: tuple[Component, ...] = (
    R2Symmetric(enzyme=active, donor=sam, spent=sah, substrate=me0, product=mono).named("prmt5_r2_first"),
    R2Symmetric(enzyme=active, donor=sam, spent=sah, substrate=mono, product=symmetric).named("prmt5_r2_second"),
    WdrContact(scaffold=chd8, partner=wdr5, assembled=bound).named("chd8_wdr5_contact"),
    WdrContact(scaffold=symmetric, partner=wdr5, assembled=held).named("r2s_wdr5_contact"),
    *(RemodelerAccess(pool=s).named("r2s_access_" + s.key.replace(".", "_")) for s in (mono, bound, wdr5)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (symmetric, wdr5, held)}
