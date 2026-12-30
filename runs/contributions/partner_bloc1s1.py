"""Reversible BLOC1S1 contact with the existing DCTN2 pool."""
from cellmodel import T, U
from runs.contributions.l12_dctn2 import p50 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 BLOC1S1 P78537 and DCTN2 Q13561.
# BLOC1S1 localization, GO:0005829 cytosol (IDA, PMID 22309213).
# DCTN2 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000135441 at 341.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 38726 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000135441 and ENSG00000175203.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# DCTN2 functional context, GO:0030507 spectrin binding (IDA, PMID 23704327).
# Assume one occupied DCTN2 equivalent is unavailable for assembly of the dynactin shoulder
# (DynactinAssembly.p50) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "BLOC1S1", "DCTN2", existing, nuclear=False, ncpm=341.2,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
