"""Reversible GABPB2 contact with the existing SNRPB2 pool."""
from cellmodel import T, U
from runs.contributions.l04_snrpb2 import b as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 GABPB2 Q8TAK5 and SNRPB2 P08579.
# GABPB2 localization, GO:0005634 nucleus (IDA, PMID 9857059).
# SNRPB2 localization, GO:0005634 nucleus (IDA, PMID 28076346).
# Human Protein Atlas, hepatocyte RNA ENSG00000143458 at 10.4 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 33012 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000143458 and ENSG00000125870.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# SNRPB2 functional context, GO:0000398 mRNA splicing, via spliceosome (IDA, PMID
# 28076346).
# Assume one occupied SNRPB2 equivalent is unavailable for incorporation with SNRPA1 into
# the U2 core (U2CoreProgression.b) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "GABPB2", "SNRPB2", existing, nuclear=True, ncpm=10.4,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
