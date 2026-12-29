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
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_rbpms as reporter, l07_znf217_p15 as locus
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TgifContact(CtBPContact):
    source = "Borrow CtBP footprint capture 1/(U T) and release 0.5/T for both loci."


free, masked, held = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_tgif1", "smad_reporter_tgif1", "cdkn2b_smad_tgif1",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("tgif1_access"),
    Access(pool=locus.induced).named("cdkn2b_smad_access"),
    TgifContact(reader=free, free=reporter.occupied, bound=masked).named("tgif1_reporter"),
    TgifContact(reader=free, free=locus.induced, bound=held).named("tgif1_cdkn2b"),
    # TGIF1 release and HDAC1 docking (l07_tgif1_hdac1) both draw on each
    # masked site. Their one policy each sits here with the owner.
    Access(pool=masked).named("tgif1_reporter_masked_access"),
    Access(pool=held).named("tgif1_cdkn2b_masked_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
