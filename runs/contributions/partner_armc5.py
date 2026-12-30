"""Reversible ARMC5 contact with the existing CNOT2 pool."""
from cellmodel import T, U
from runs.contributions.l04_cnot2 import second as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ARMC5 Q96C12 and CNOT2 Q9NZN8.
# ARMC5 localization, GO:0005737 cytoplasm (IDA, PMID 35862218).
# CNOT2 localization, GO:0005737 cytoplasm (IDA, PMID 21299754).
# Human Protein Atlas, hepatocyte RNA ENSG00000140691 at 35.6 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 24874 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000140691 and ENSG00000111596.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# CNOT2 functional context, GO:0004535 poly(A)-specific ribonuclease activity (IMP, PMID
# 21299754).
# Assume one occupied CNOT2 equivalent is unavailable for association with CNOT3
# (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ARMC5", "CNOT2", existing, nuclear=False, ncpm=35.6,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
