"""Reversible STAM2 contact with the existing UBQLN2 pool."""
from cellmodel import T, U
from runs.contributions.l11_ubqln2 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 STAM2 O75886 and UBQLN2 Q9UHD9.
# STAM2 localization, GO:0005737 cytoplasm (IDA).
# UBQLN2 localization, GO:0005737 cytoplasm (IDA, PMID 18199683).
# Human Protein Atlas, hepatocyte RNA ENSG00000115145 at 32 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 27425 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000115145 and ENSG00000188021.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# UBQLN2 functional context, GO:0031593 polyubiquitin modification-dependent protein
# binding (IBA).
# Assume one occupied UBQLN2 equivalent is unavailable for association with EPN1
# (UIMBinding.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "STAM2", "UBQLN2", existing, nuclear=False, ncpm=32.0,
    association=0.25 / (U * T), release=2 / T,
    resident=False,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
