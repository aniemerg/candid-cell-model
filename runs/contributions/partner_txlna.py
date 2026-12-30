"""Reversible TXLNA contact with the existing SNF8 pool."""
from cellmodel import T, U
from runs.contributions.l07_snf8 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TXLNA P40222 and SNF8 Q96H20.
# TXLNA localization, GO:0005737 cytoplasm (IDA).
# SNF8 localization, GO:0005737 cytoplasm (IDA, PMID 22978549).
# Human Protein Atlas, hepatocyte RNA ENSG00000084652 at 40.6 nCPM. A relative template
# input only.
# Reviewed human UniProtKB P40222 reports binding to syntaxins outside assembled SNARE
# complexes, PMID 12558796.
# HI-union binary map, PMID 32296183, row 9841 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000084652 and ENSG00000159210.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# SNF8 functional context, GO:0042176 regulation of protein catabolic process (IMP, PMID
# 17714434).
# Assume one occupied SNF8 equivalent is unavailable for assembly with VPS36 in the
# ESCRT-II core (CoreExchange.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TXLNA", "SNF8", existing, nuclear=False, ncpm=40.6,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
