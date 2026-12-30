"""Reversible TLK1 contact with the existing ASF1A pool."""
from cellmodel import T, U
from runs.contributions.l02_asf1a import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TLK1 Q9UKI8 and ASF1A Q9Y294.
# TLK1 localization, GO:0005634 nucleus (IDA, PMID 10523312).
# ASF1A localization, GO:0005634 nucleus (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000198586 at 126.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 25069 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000198586 and ENSG00000111875.
# ASF1A functional context, GO:0042393 histone binding (IDA, PMID 10759893).
# Assume one occupied ASF1A equivalent is unavailable for histone H3.1/H4 loading for
# transfer to CAF-1 (AsfOneALoading.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TLK1", "ASF1A", existing, nuclear=True, ncpm=126.5,
    association=1 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
