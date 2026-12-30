"""Reversible ZBTB8A contact with the existing PRPF3 pool."""
from cellmodel import T, U
from runs.contributions.l04_prpf4 import three as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZBTB8A Q96BR9 and PRPF3 O43395.
# ZBTB8A localization, GO:0005634 nucleus (IBA).
# PRPF3 localization, GO:0005634 nucleus (IDA, PMID 20595234).
# Human Protein Atlas, hepatocyte RNA ENSG00000160062 at 5.8 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 28969 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000160062 and ENSG00000117360.
# PRPF3 functional context, GO:0000398 mRNA splicing, via spliceosome (IDA, PMID 28781166).
# Assume one occupied PRPF3 equivalent is unavailable for pairing with PRPF4
# (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZBTB8A", "PRPF3", existing, nuclear=True, ncpm=5.8,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
