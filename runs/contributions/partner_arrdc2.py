"""Reversible ARRDC2 contact with the existing EPN2 pool."""
from cellmodel import T, U
from runs.contributions.l01_epn2 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ARRDC2 Q8TBH0 and EPN2 O95208.
# ARRDC2 localization, GO:0005737 cytoplasm (IBA).
# EPN2 localization, GO:0005737 cytoplasm (EXP, PMID 10567358).
# Human Protein Atlas, hepatocyte RNA ENSG00000105643 at 10.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 6913 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000105643 and ENSG00000072134.
# EPN2 functional context, GO:0030276 clathrin binding (IBA).
# Assume one occupied EPN2 equivalent is unavailable for capture of ubiquitinated surface
# cargo (EpnSelection.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ARRDC2", "EPN2", existing, nuclear=False, ncpm=10.2,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
