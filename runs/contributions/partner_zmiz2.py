"""Reversible ZMIZ2 contact with the existing INTS4 pool."""
from cellmodel import T, U
from runs.contributions.l04_ints9 import ints4 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZMIZ2 Q8NF64 and INTS4 Q96HW7.
# ZMIZ2 localization, GO:0005634 nucleus (IDA, PMID 16051670).
# INTS4 localization, GO:0005634 nucleus (IDA, PMID 29471365).
# Human Protein Atlas, hepatocyte RNA ENSG00000122515 at 24.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 31158 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000122515 and ENSG00000149262.
# INTS4 functional context, GO:0016180 snRNA processing (IDA, PMID 16239144).
# Assume one occupied INTS4 equivalent is unavailable for Integrator cleavage module
# assembly (CleavageModule.ints4) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZMIZ2", "INTS4", existing, nuclear=True, ncpm=24.9,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
