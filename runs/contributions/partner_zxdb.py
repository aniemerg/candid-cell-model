"""Reversible ZXDB contact with the existing ZGPAT pool."""
from cellmodel import T, U
from runs.contributions.l07_zgpat import zgpat as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZXDB P98169 and ZGPAT Q8N5A5.
# ZXDB localization, GO:0005634 nucleus (IBA).
# ZGPAT localization, GO:0005634 nucleus (IDA, PMID 19644445).
# Human Protein Atlas, hepatocyte RNA ENSG00000198455 at 13.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 62615 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000198455 and ENSG00000197114.
# ZGPAT functional context, GO:0001227 DNA-binding transcription repressor activity, RNA
# polymerase II-specific (IDA, PMID 19644445).
# Assume one occupied ZGPAT equivalent is unavailable for recruitment of NuRD to a promoter
# (ZipCapture.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZXDB", "ZGPAT", existing, nuclear=True, ncpm=13.3,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
