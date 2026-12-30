"""Reversible BAZ2B contact with the existing TFIP11 pool."""
from cellmodel import T, U
from runs.contributions.l04_ils import tfip11 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 BAZ2B Q9UIF8 and TFIP11 Q9UBB9.
# BAZ2B localization, GO:0005634 nucleus (IDA, PMID 25593309).
# TFIP11 localization, GO:0005730 nucleolus (IDA, PMID 17389648).
# Human Protein Atlas, hepatocyte RNA ENSG00000123636 at 104.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 13813 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000123636 and ENSG00000100109.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# TFIP11 functional context, GO:0000390 spliceosomal complex disassembly (IMP, PMID
# 19103666).
# Assume one occupied TFIP11 equivalent is unavailable for entry into the late spliceosome
# disassembly pathway (IntronRelease.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "BAZ2B", "TFIP11", existing, nuclear=True, ncpm=104.9,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
