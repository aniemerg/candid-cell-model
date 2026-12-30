"""Reversible BCCIP contact with the existing RALY pool."""
from cellmodel import T, U
from runs.contributions.l04_raly import raly as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 BCCIP Q9P287 and RALY Q9UKM9.
# BCCIP localization, GO:0005654 nucleoplasm (IDA).
# RALY localization, GO:0005634 nucleus (IDA, PMID 22720776).
# Human Protein Atlas, hepatocyte RNA ENSG00000107949 at 66.7 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 22803 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000107949 and ENSG00000125970.
# RALY functional context, GO:0000398 mRNA splicing, via spliceosome (IC, PMID 11991638).
# Assume one occupied RALY equivalent is unavailable for association with the SREBF2/NF-Y
# assembly (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "BCCIP", "RALY", existing, nuclear=True, ncpm=66.7,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
