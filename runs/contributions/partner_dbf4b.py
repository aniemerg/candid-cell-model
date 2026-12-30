"""Reversible DBF4B contact with the existing SGF29 pool."""
from cellmodel import T, U
from runs.contributions.l07_sgf29 import reader as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 DBF4B Q8NFT6 and SGF29 Q96ES7.
# DBF4B localization, GO:0005634 nucleus (IDA, PMID 12065429).
# SGF29 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000161692 at 1.8 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 50484 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000161692 and ENSG00000176476.
# SGF29 functional context, GO:0140002 histone H3K4me3 reader activity (IDA, PMID
# 26421618).
# Assume one occupied SGF29 equivalent is unavailable for addition of the histone reader to
# SAGA (CompleteSaga.reader) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "DBF4B", "SGF29", existing, nuclear=True, ncpm=1.8,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
