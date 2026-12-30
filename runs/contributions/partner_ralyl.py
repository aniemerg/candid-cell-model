"""Reversible RALYL contact with the existing RALY pool."""
from cellmodel import T, U
from runs.contributions.l04_raly import raly as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 RALYL Q86SE5 and RALY Q9UKM9.
# RALYL localization, GO:0005654 nucleoplasm (IDA).
# RALY localization, GO:0005634 nucleus (IDA, PMID 22720776).
# Human Protein Atlas, hepatocyte RNA ENSG00000184672 at 1.8 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 33112 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000184672 and ENSG00000125970.
# RALY functional context, GO:0000398 mRNA splicing, via spliceosome (IC, PMID 11991638).
# Assume one occupied RALY equivalent is unavailable for association with the SREBF2/NF-Y
# assembly (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "RALYL", "RALY", existing, nuclear=True, ncpm=1.8,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
