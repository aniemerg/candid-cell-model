"""Reversible NUTF2 contact with the existing RPRD1B pool."""
from cellmodel import T, U
from runs.contributions.l07_rprd1b import chain as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 NUTF2 P61970 and RPRD1B Q9NQG5.
# NUTF2 localization, GO:0005654 nucleoplasm (IDA, PMID 10679025).
# RPRD1B localization, GO:0005634 nucleus (IDA, PMID 22231121).
# Human Protein Atlas, hepatocyte RNA ENSG00000102898 at 24.1 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 16122 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000102898 and ENSG00000101413.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# RPRD1B functional context, GO:0000993 RNA polymerase II complex binding (IDA, PMID
# 22264791).
# Assume one occupied RPRD1B equivalent is unavailable for RPRD1B homodimerization
# (RprdPair.chain) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "NUTF2", "RPRD1B", existing, nuclear=True, ncpm=24.1,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
