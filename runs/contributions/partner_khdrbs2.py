"""Reversible KHDRBS2 contact with the existing YTHDC1 pool."""
from cellmodel import T, U
from runs.contributions.l04_clk_srsf3 import reader as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 KHDRBS2 Q5VWX1 and YTHDC1 Q96MU7.
# KHDRBS2 localization, GO:0005654 nucleoplasm (TAS).
# YTHDC1 localization, GO:0005634 nucleus (IDA, PMID 20167602).
# Human Protein Atlas, hepatocyte RNA ENSG00000112232 at 0.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 9739 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000112232 and ENSG00000083896.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956, HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# YTHDC1 functional context, GO:1990247 N6-methyladenosine-containing RNA reader activity
# (IDA, PMID 25242552).
# Assume one occupied YTHDC1 equivalent is unavailable for recruitment during methylated
# RNA export (MethylatedExport.reader) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "KHDRBS2", "YTHDC1", existing, nuclear=True, ncpm=0.3,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
