"""Reversible TCEANC contact with the existing NAB2 pool."""
from cellmodel import T, U
from runs.contributions.l07_nab2 import chain as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TCEANC Q8N8B7 and NAB2 Q15742.
# TCEANC localization, GO:0005634 nucleus (IBA).
# NAB2 localization, GO:0005654 nucleoplasm (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000176896 at 5 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 53890 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000176896 and ENSG00000166886.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# NAB2 functional context, GO:0016480 negative regulation of transcription by RNA
# polymerase III (IDA, PMID 8668170).
# Assume one occupied NAB2 equivalent is unavailable for association with the EGR1 reporter
# (Nab2Mask.repressor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TCEANC", "NAB2", existing, nuclear=True, ncpm=5.0,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
