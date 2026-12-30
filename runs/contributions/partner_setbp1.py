"""Reversible SETBP1 contact with the existing YAF2 pool."""
from cellmodel import T, U
from runs.contributions.l07_yaf2 import yaf2 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 SETBP1 Q9Y6X0 and YAF2 Q8IY57.
# SETBP1 localization, GO:0005634 nucleus (IDA, PMID 11231286).
# YAF2 localization, GO:0005634 nucleus (IDA, PMID 11593398).
# Human Protein Atlas, hepatocyte RNA ENSG00000152217 at 190.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 1944 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000152217 and ENSG00000015153.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# YAF2 functional context, GO:0003714 transcription corepressor activity (IDA, PMID
# 12706874).
# Assume one occupied YAF2 equivalent is unavailable for variant PRC1 assembly
# (VariantAssembly.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "SETBP1", "YAF2", existing, nuclear=True, ncpm=190.5,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
