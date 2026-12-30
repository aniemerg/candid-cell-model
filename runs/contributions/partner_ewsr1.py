"""Reversible EWSR1 contact with the existing CPSF7 pool."""
from cellmodel import T, U
from runs.contributions.l04_cfim59 import large as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 EWSR1 Q01844 and CPSF7 Q8N684.
# EWSR1 localization, GO:0005654 nucleoplasm (IDA).
# CPSF7 localization, GO:0005634 nucleus (IDA, PMID 19864460).
# Human Protein Atlas, hepatocyte RNA ENSG00000182944 at 92.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 46374 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000182944 and ENSG00000149532.
# CPSF7 functional context, GO:0031124 mRNA 3'-end processing (IDA, PMID 20695905).
# Assume one occupied CPSF7 equivalent is unavailable for assembly with the NUDT21 dimer
# during 3' processing (TerminalExon.large) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "EWSR1", "CPSF7", existing, nuclear=True, ncpm=92.9,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
