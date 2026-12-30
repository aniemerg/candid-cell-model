"""Reversible ZSCAN22 contact with the existing PRPF31 pool."""
from cellmodel import T, U
from runs.contributions.l04_u4_snu13 import prpf31 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZSCAN22 P10073 and PRPF31 Q8WWY3.
# ZSCAN22 localization, GO:0005634 nucleus (IBA).
# PRPF31 localization, GO:0005634 nucleus (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000182318 at 2.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 20273 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000182318 and ENSG00000105618.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# PRPF31 functional context, GO:0030621 U4 snRNA binding (IDA, PMID 16857676).
# Assume one occupied PRPF31 equivalent is unavailable for recruitment to an
# SNU13-containing U4 particle (U4Recruitment.prpf31) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZSCAN22", "PRPF31", existing, nuclear=True, ncpm=2.2,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
