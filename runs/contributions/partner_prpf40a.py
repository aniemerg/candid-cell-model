"""Reversible PRPF40A contact with the existing SREK1 pool."""
from cellmodel import T, U
from runs.contributions.l04_srek1 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PRPF40A O75400 and SREK1 Q8WXA9.
# PRPF40A localization, GO:0005654 nucleoplasm (TAS).
# SREK1 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000196504 at 107.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 47662 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000196504 and ENSG00000153914.
# SREK1 functional context, GO:0003723 RNA binding (HDA, PMID 22681889).
# Assume one occupied SREK1 equivalent is unavailable for pairing with SRSF2
# (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PRPF40A", "SREK1", existing, nuclear=True, ncpm=107.3,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
