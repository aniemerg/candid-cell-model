"""Reversible DAZAP2 contact with the existing EPN1 pool."""
from cellmodel import T, U
from runs.contributions.l11_ubqln2 import epn1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 DAZAP2 Q15038 and EPN1 Q9Y6I3.
# DAZAP2 localization, GO:0005737 cytoplasm (IDA, PMID 17984221).
# EPN1 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000183283 at 203.6 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 4813 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000183283 and ENSG00000063245.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# EPN1 functional context, GO:0030276 clathrin binding (IBA).
# Assume one occupied EPN1 equivalent is unavailable for association with UBQLN2
# (UIMBinding.adaptor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "DAZAP2", "EPN1", existing, nuclear=False, ncpm=203.6,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
