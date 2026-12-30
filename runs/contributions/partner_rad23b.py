"""Reversible RAD23B contact with the existing UBQLN2 pool."""
from cellmodel import T, U
from runs.contributions.l11_ubqln2 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 RAD23B P54727 and UBQLN2 Q9UHD9.
# RAD23B localization, GO:0005829 cytosol (IDA).
# UBQLN2 localization, GO:0005737 cytoplasm (IDA, PMID 18199683).
# Human Protein Atlas, hepatocyte RNA ENSG00000119318 at 337.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 29580 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000119318 and ENSG00000188021.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# UBQLN2 functional context, GO:0016241 regulation of macroautophagy (IMP, PMID 20529957).
# Assume one occupied UBQLN2 equivalent is unavailable for association with EPN1
# (UIMBinding.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "RAD23B", "UBQLN2", existing, nuclear=False, ncpm=337.3,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
