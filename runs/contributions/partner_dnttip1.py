"""Reversible DNTTIP1 contact with the existing MFAP1 pool."""
from cellmodel import T, U
from runs.contributions.l04_major_b import mfap1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 DNTTIP1 Q9H147 and MFAP1 P55081.
# DNTTIP1 localization, GO:0005634 nucleus (IDA, PMID 11473582).
# MFAP1 localization, GO:0005634 nucleus (IDA, PMID 28781166).
# Human Protein Atlas, hepatocyte RNA ENSG00000101457 at 22.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 16188 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000101457 and ENSG00000140259.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# MFAP1 functional context, GO:0000398 mRNA splicing, via spliceosome (IDA, PMID 28781166).
# Assume one occupied MFAP1 equivalent is unavailable for pairing with PRPF38A
# (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "DNTTIP1", "MFAP1", existing, nuclear=True, ncpm=22.3,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
