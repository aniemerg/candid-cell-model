"""Reversible NINL contact with the existing DCTN5 pool."""
from cellmodel import T, U
from runs.contributions.l01b_dctn6_dctn5 import p25 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 NINL Q9Y2I6 and DCTN5 Q9BTE1.
# NINL localization, GO:0005829 cytosol (IDA).
# DCTN5 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000101004 at 12.4 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 15660 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000101004 and ENSG00000166847.
# DCTN5 functional context, GO:0005869 dynactin complex (IBA).
# Assume one occupied DCTN5 equivalent is unavailable for incorporation into the dynactin
# pointed end (PointedEndSubunit.incoming) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "NINL", "DCTN5", existing, nuclear=False, ncpm=12.4,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
