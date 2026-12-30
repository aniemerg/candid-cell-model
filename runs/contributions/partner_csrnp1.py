"""Reversible CSRNP1 contact with the existing PRPF18 pool."""
from cellmodel import T, U
from runs.contributions.l04_prpf18 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 CSRNP1 Q96S65 and PRPF18 Q99633.
# CSRNP1 localization, GO:0005654 nucleoplasm (IDA).
# PRPF18 localization, GO:0005634 nucleus (TAS, PMID 9000057).
# Human Protein Atlas, hepatocyte RNA ENSG00000144655 at 45.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 44212 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000144655 and ENSG00000165630.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# PRPF18 functional context, GO:0008380 RNA splicing (TAS, PMID 9000057).
# Assume one occupied PRPF18 equivalent is unavailable for pairing with PPIH
# (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "CSRNP1", "PRPF18", existing, nuclear=True, ncpm=45.3,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
