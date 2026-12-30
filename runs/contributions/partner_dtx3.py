"""Reversible DTX3 contact with the existing UBE2D4 pool."""
from cellmodel import T, U
from runs.contributions.l09_ube2d4 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 DTX3 Q8N9I9 and UBE2D4 Q9Y2X8.
# DTX3 localization, GO:0005634 nucleus (IDA, PMID 31854042).
# UBE2D4 localization, GO:0005634 nucleus (IBA).
# Human Protein Atlas, hepatocyte RNA ENSG00000178498 at 0.1 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 8709 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000178498 and ENSG00000078967.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# UBE2D4 functional context, GO:0016567 protein ubiquitination (IDA, PMID 21685362).
# Assume one occupied UBE2D4 equivalent is unavailable for ubiquitin charging by UBA1
# (RAD6Charging.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "DTX3", "UBE2D4", existing, nuclear=True, ncpm=0.1,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
