"""PMID 20385766, mouse liver and promoter studies support
CLOCK-BMAL1 activation of Klf10. Q13118 KLF10 function annotation
supports ARNTL promoter repression. Transfer both directions to an
optional hepatic pulse. Use 0.001 U additional background Pol II
weight for KLF10, rapid export and immediate nuclear entry on
translation. Resolve one KLF10 at the GC box of an already
coactivated ARNTL promoter. Assume coactivators remain held and
output pauses during occupancy. Count repressed sites in RORA,
EP300 and KLF10 totals and E-box complexes in CLOCK-BMAL1.
Compare new BMAL1 and free p300 at equal RORA with and without
accessible KLF10 promoter. No circadian timing inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_arntl as bm
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


site, bound, free, repressed = (cell.stock(nucleus, name, U) for name in (
    "klf10_ebox", "clock_bmal1_klf10", "free_klf10", "arntl_rora_p300_klf10",
))
message, inactive, busy = (cell.stock(cytosol, "klf10_" + key, U)
                           for key in ("mrna", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    # Assume 1 T capture at unit activator or repressor and 2 T
    # residence as for the ARNTL coactivator.
    CapPartner(cap=site, partner=bm.clock_bmal1, occupied=bound,
               association=1 / (U * T)).named("klf10_ebox_capture"),
    bm.MNTTemplate(productive=bm.ac.productive, actb=bm.tx.actb_available, aldh2=bm.tx.aldh2_available,
                   available=bound, message=message).named("klf10_output"),
    bm.tr.MessageDecay(message=message, inactive=inactive).named("klf10_decay"),
    bm.tr.Translation(message=message, free=bm.tr.free, engaged=busy, product=free).named("klf10_translation"),
    Access(pool=free).named("klf10_access"),
    degradation(free, 0.1 / T, source="Borrow free BMAL1 lifetime of 10 T."),
    CapPartner(cap=bm.active, partner=free, occupied=repressed,
               association=1 / (U * T)).named("klf10_arntl_repression"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, free, repressed, message, inactive, busy)}
