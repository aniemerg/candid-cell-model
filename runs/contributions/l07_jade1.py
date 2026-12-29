"""K4me3 contacts divert an existing JADE1-HBO1 cohort from H4 to H3.

R-HSA-3318413 and 10.1038/s41594-024-01245-2 support methyl-state
dependent substrate choice. Use the optional ING4:JADE1:KAT7:MEAF6
complex in l07_h4. Approximate a K4-hypermethylated neighborhood by
one occupied K4me3 equivalent per complex. K14 serves as a reporter
for H3 acetylation borrowed from BRPF3-HBO1 (PMID 26620551). Exact
JADE1 lysine preference and same-tail coincidence are unresolved.

At fixed JADE1 and donor allocations move 0.5 U from K4me0 to K4me3.
Follow KDM5C availability of substrate, H4K12 writing and K14-sensitive
MORF output. Bound enzyme cannot also write H4. Count each contact
once toward K4me3 and JADE1. Each K14 transfer uses one shared H3
donor and returns CoA. The H4 donor budget remains separate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_pcaf989 import h3, h3ac
from runs.contributions.l07_h4 import jade1_hbo1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k18 import K18Writing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.nuclear_inventory import cell, nucleus


class JadeContact(NucleosomeContact):
    source = "R-HSA-3318413. Borrow common reader 1/(U T) capture and 2 T residence."


class JadeTransfer(K18Writing):
    source = "Borrow BRPF3-HBO1 K14 dilute 0.125/(U² T) rate, buffered protons."


bound = cell.stock(nucleus, "jade1_hbo1_h3k4me3", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
parts: tuple[Component, ...] = (
    JadeContact(reader=jade1_hbo1, free=me3, bound=bound),
    JadeTransfer(enzyme=bound, acceptor=h3, marked=h3ac, donor=acetyl_coa,
                 coa=coa, activity=0.125 / (U * U * T)),
    RemodelerAccess(pool=me3).named("h3k4_me3_access"),
    RemodelerAccess(pool=jade1_hbo1).named("jade1_hbo1_access"),
)
