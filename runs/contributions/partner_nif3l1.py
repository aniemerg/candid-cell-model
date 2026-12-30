"""Reversible NIF3L1 contact with the existing POLR1C pool."""
from cellmodel import T, U
from runs.contributions.l06_rpac import rpac1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 NIF3L1 Q9GZT8 and POLR1C O15160.
# NIF3L1 localization, UniProtKB nucleus (reviewed).
# POLR1C localization, GO:0005634 nucleus (IDA, PMID 33335104).
# Human Protein Atlas, hepatocyte RNA ENSG00000196290 at 11.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 56786 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000196290 and ENSG00000171453.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# POLR1C functional context, GO:0006383 transcription by RNA polymerase III (IDA, PMID
# 33558764).
# Assume one occupied POLR1C equivalent is unavailable for formation of the POLR1C/POLR1D
# core pair (CorePair.rpa49) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "NIF3L1", "POLR1C", existing, nuclear=True, ncpm=11.5,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
