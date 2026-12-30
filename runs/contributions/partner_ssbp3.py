"""Reversible SSBP3 contact with the existing NXT2 pool."""
from cellmodel import T, U
from runs.contributions.l04_nxt2 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 SSBP3 Q9BWW4 and NXT2 Q9NPJ8.
# SSBP3 localization, GO:0005634 nucleus (IBA).
# NXT2 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000157216 at 187.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 16466 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000157216 and ENSG00000101888.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# NXT2 functional context, GO:0016973 poly(A)+ mRNA export from nucleus (IBA).
# Assume one occupied NXT2 equivalent is unavailable for pairing with the RNA export factor
# NXF1 (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "SSBP3", "NXT2", existing, nuclear=True, ncpm=187.3,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
