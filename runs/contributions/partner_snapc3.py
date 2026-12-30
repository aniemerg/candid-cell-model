"""Reversible SNAPC3 contact with the existing SNRNP35 pool."""
from cellmodel import T, U
from runs.contributions.l02_snrnp35 import factor as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 SNAPC3 Q92966 and SNRNP35 Q16560.
# SNAPC3 localization, GO:0005654 nucleoplasm (IDA).
# SNRNP35 localization, GO:0005634 nucleus (IDA, PMID 18559850).
# Human Protein Atlas, hepatocyte RNA ENSG00000164975 at 24.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 52712 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000164975 and ENSG00000184209.
# SNRNP35 functional context, GO:0008380 RNA splicing (IC, PMID 15146077).
# Assume one occupied SNRNP35 equivalent is unavailable for completion of the minor U11
# particle (MinorCompletion.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "SNAPC3", "SNRNP35", existing, nuclear=True, ncpm=24.2,
    association=1 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
