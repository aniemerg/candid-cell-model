"""Human TGIF1–SMAD2 MH2 contact (doi:10.1002/1873-3468.70073)
and promoter repression (Wotton et al., Cell 1999, PII
S0092867400807126) motivate reversible masking of DNA-bound SMAD2.
Assume available corepressors and exclusion of SKI and SnoN. Extend
the reporter logic to the optional permissive CDKN2B context of
l07_znf217_p15 as a hypothesis. No site-specific affinity inferred.

At equal imported SMAD2:SMAD4 and accessible sites vary TGIF1.
Compare reporter output, SKI occupancy and p15 available to CDK4.
Each masked site retains one SMAD pair with existing phosphates,
one footprint and one nuclear TGIF1 until dissociation. Reporter
allocation belongs to l09_rnf111. No new transcriptional weight.

R-HSA-2106586 adds the third site: TGIF with SMAD inhibits SERPINE1
while WWTR1:SMAD stimulates it and SMAD7 blocks it. Wotton 1999
(Cell, PII S0092867400807126) is the corepressor report already cited
above, and PMID 11427533 covers the several modes by which TGIF
represses; neither assigns a site-specific affinity, so the same
footprint capture is used here. The cell already had both of the
other arms at that promoter: l07_wwtr1_serpine1 puts a TAZ-retained
SMAD2:SMAD4 on the shared SERPINE1 slot of l07_serpine1, and
l07_smad7_pai has SMAD7 blocking it. Only the TGIF arm was missing.
It is added as a third mask, on the SMAD3:SMAD4 complex that
l07_men1_smad3 holds on that slot, so a masked site keeps its SMAD
pair and its element but templates nothing, which is what lowers
SERPINE1 message, ER entry and secreted PAI-1. The SMAD-occupied
site it masks gained a second claimant from this change, so that
pool's one policy was added to its owner l07_men1_smad3. HDAC1
docking on this new masked site, which l07_tgif1_hdac1 does for the
other two, is not wired here and is unknown, not zero. The TAZ-held
and clock-bound states of the same promoter are not masked, since
nothing assigns TGIF to them.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import (
    l07_men1_smad3 as pai, l07_rbpms as reporter, l07_znf217_p15 as locus,
)
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TgifContact(CtBPContact):
    source = "Borrow CtBP footprint capture 1/(U T) and release 0.5/T for both loci."


free, masked, held, pai_masked = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_tgif1", "smad_reporter_tgif1", "cdkn2b_smad_tgif1",
    "serpine1_smad3_smad4_tgif1",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("tgif1_access"),
    Access(pool=locus.induced).named("cdkn2b_smad_access"),
    TgifContact(reader=free, free=reporter.occupied, bound=masked).named("tgif1_reporter"),
    TgifContact(reader=free, free=locus.induced, bound=held).named("tgif1_cdkn2b"),
    TgifContact(reader=free, free=pai.occupied, bound=pai_masked).named("tgif1_serpine1"),
    # TGIF1 release and HDAC1 docking (l07_tgif1_hdac1) both draw on each
    # masked site. Their one policy each sits here with the owner.
    Access(pool=masked).named("tgif1_reporter_masked_access"),
    Access(pool=held).named("tgif1_cdkn2b_masked_access"),
    # No HDAC1 route reaches the SERPINE1 masked site yet, so its only
    # claimant is release below; it takes a policy anyway so that adding one
    # beside it later needs no second declaration.
    Access(pool=pai_masked).named("tgif1_serpine1_masked_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
