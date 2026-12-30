"""Reversible ZMYM6 contact with the existing NRF1 pool."""
from cellmodel import T, U
from runs.contributions.l03_nrf1 import single as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZMYM6 O95789 and NRF1 Q16656.
# ZMYM6 localization, GO:0005654 nucleoplasm (IDA).
# NRF1 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000163867 at 0.8 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 21392 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000163867 and ENSG00000106459.
# NRF1 functional context, GO:0001228 DNA-binding transcription activator activity, RNA
# polymerase II-specific (IDA, PMID 19674972).
# Assume one occupied NRF1 equivalent is unavailable for NRF1 homodimerization
# (NrfPairing.single) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZMYM6", "NRF1", existing, nuclear=True, ncpm=0.8,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
