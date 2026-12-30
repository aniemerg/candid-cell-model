"""Reversible ZSCAN12 contact with the existing CENPH pool."""
from cellmodel import T, U
from runs.contributions.l07_cenph import h as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZSCAN12 O43309 and CENPH Q9H3R5.
# ZSCAN12 localization, GO:0005634 nucleus (IBA).
# CENPH localization, GO:0005634 nucleus (IDA, PMID 11092768).
# Human Protein Atlas, hepatocyte RNA ENSG00000158691 at 3.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 47498 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000158691 and ENSG00000153044.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# CENPH functional context, GO:0043515 kinetochore binding (IDA, PMID 11092768).
# Assume one occupied CENPH equivalent is unavailable for assembly of the CENPH/CENPK pair
# (CenpHK.scaffold) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZSCAN12", "CENPH", existing, nuclear=True, ncpm=3.5,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
