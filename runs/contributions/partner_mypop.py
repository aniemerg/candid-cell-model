"""Reversible MYPOP contact with the existing TRA2B pool."""
from cellmodel import T, U
from runs.contributions.l04_rbmx import tra2b as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 MYPOP Q86VE0 and TRA2B P62995.
# MYPOP localization, GO:0005634 nucleus (IBA).
# TRA2B localization, GO:0005634 nucleus (IDA, PMID 10749975).
# Human Protein Atlas, hepatocyte RNA ENSG00000176182 at 4.7 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 39502 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000176182 and ENSG00000136527.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# TRA2B functional context, GO:0036002 pre-mRNA binding (IDA, PMID 25689357).
# Assume one occupied TRA2B equivalent is unavailable for assembly on pre-mRNA during
# splice selection (SmnSpliceChoice.tra2b) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "MYPOP", "TRA2B", existing, nuclear=True, ncpm=4.7,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
