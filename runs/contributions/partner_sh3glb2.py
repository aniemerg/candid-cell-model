"""Reversible SH3GLB2 contact with the existing TBC1D7 pool."""
from cellmodel import T, U
from runs.contributions.l02_tsc1 import final as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 SH3GLB2 Q9NR46 and TBC1D7 Q9P0N9.
# SH3GLB2 localization, GO:0005737 cytoplasm (IDA, PMID 11161816).
# TBC1D7 localization, GO:0005829 cytosol (IDA, PMID 24529379).
# Human Protein Atlas, hepatocyte RNA ENSG00000148341 at 12 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 44766 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000148341 and ENSG00000145979.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# TBC1D7 functional context, GO:0062078 TSC1-TSC2 complex binding (IBA).
# Assume one occupied TBC1D7 equivalent is unavailable for assembly with the TSC1/TSC2 core
# (TscCompletion.final) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "SH3GLB2", "TBC1D7", existing, nuclear=False, ncpm=12.0,
    association=0.25 / (U * T), release=1 / T,
    resident=False,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
