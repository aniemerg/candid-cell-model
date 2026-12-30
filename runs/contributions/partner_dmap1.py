"""Reversible DMAP1 contact with the existing PFDN1 pool."""
from cellmodel import T, U
from runs.contributions.l02_pfdn1 import one as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 DMAP1 Q9NPF5 and PFDN1 O60925.
# DMAP1 localization, GO:0005737 cytoplasm (IDA, PMID 15367675).
# PFDN1 localization, GO:0005737 cytoplasm (IBA).
# Human Protein Atlas, hepatocyte RNA ENSG00000178028 at 22.8 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 26172 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000178028 and ENSG00000113068.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# PFDN1 functional context, GO:0140309 unfolded protein holdase activity (IDA, PMID
# 30955883).
# Assume one occupied PFDN1 equivalent is unavailable for canonical prefoldin assembly
# (CanonicalPrefoldin.one) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "DMAP1", "PFDN1", existing, nuclear=False, ncpm=22.8,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
