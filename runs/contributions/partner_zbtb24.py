"""Reversible ZBTB24 contact with the existing PHC2 pool."""
from cellmodel import T, U
from runs.contributions.l07_canonical import phc2 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZBTB24 O43167 and PHC2 Q8IXK0.
# ZBTB24 localization, UniProtKB nucleus (reviewed).
# PHC2 localization, GO:0005634 nucleus (IDA, PMID 21282530).
# Human Protein Atlas, hepatocyte RNA ENSG00000112365 at 3 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 25514 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000112365 and ENSG00000134686.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# PHC2 functional context, GO:0003682 chromatin binding (IBA).
# Assume one occupied PHC2 equivalent is unavailable for canonical PRC1 assembly
# (CanonicalAssembly.phc) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZBTB24", "PHC2", existing, nuclear=True, ncpm=3.0,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
