"""Reversible ARL6IP4 contact with the existing SREK1 pool."""
from cellmodel import T, U
from runs.contributions.l04_srek1 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ARL6IP4 Q66PJ3 and SREK1 Q8WXA9.
# ARL6IP4 localization, GO:0005634 nucleus (TAS, PMID 10708573).
# SREK1 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000182196 at 9.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 47661 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000182196 and ENSG00000153914.
# SREK1 functional context, GO:0003723 RNA binding (HDA, PMID 22681889).
# Assume one occupied SREK1 equivalent is unavailable for pairing with SRSF2
# (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ARL6IP4", "SREK1", existing, nuclear=True, ncpm=9.9,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
