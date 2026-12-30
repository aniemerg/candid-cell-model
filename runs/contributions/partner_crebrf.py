"""Reversible CREBRF contact with the existing NAA10 pool."""
from cellmodel import T, U
from runs.contributions.l06_naa15 import naa10 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 CREBRF Q8IUR6 and NAA10 P41227.
# CREBRF localization, GO:0005737 cytoplasm (IDA, PMID 18391022).
# NAA10 localization, GO:0005737 cytoplasm (IDA, PMID 15496142).
# Human Protein Atlas, hepatocyte RNA ENSG00000164463 at 63.4 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 16670 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000164463 and ENSG00000102030.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# NAA10 functional context, GO:0004596 protein-N-terminal amino-acid acetyltransferase
# activity (IDA, PMID 19480662).
# Assume one occupied NAA10 equivalent is unavailable for assembly of NatA with NAA15
# (NatAssembly.ten) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "CREBRF", "NAA10", existing, nuclear=False, ncpm=63.4,
    association=1 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
