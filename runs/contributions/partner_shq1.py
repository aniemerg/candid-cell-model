"""Reversible SHQ1 contact with the existing DKC1 pool."""
from cellmodel import T, U
from runs.contributions.l05_dkc1 import preimport_dkc1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 SHQ1 Q6PI26 and DKC1 O60832.
# SHQ1 localization, GO:0005737 cytoplasm (IDA, PMID 19383767).
# DKC1 localization, GO:0005737 cytoplasm (EXP, PMID 21820037).
# Human Protein Atlas, hepatocyte RNA ENSG00000144736 at 36.1 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 19383767.
# SHQ1 binds free dyskerin before H/ACA assembly. The study reports exclusion of other core
# partners.
# DKC1 functional context, GO:0003723 RNA binding (HDA, PMID 22658674).
# The site of initial contact is uncertain. Assume a cytosolic encounter and delivery of
# free DKC1 only. Release restores access to nuclear delivery and then to NOP10 pairing in
# CoreAssembly. No co-import is modeled.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "SHQ1", "DKC1", existing, nuclear=False, ncpm=36.1,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
