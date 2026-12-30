"""Reversible TCEA2 contact with the existing GPKOW pool."""
from cellmodel import T, U
from runs.contributions.l04_gpkow import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TCEA2 Q15560 and GPKOW Q92917.
# TCEA2 localization, GO:0005654 nucleoplasm (IDA).
# GPKOW localization, GO:0005634 nucleus (IDA, PMID 21880142).
# Human Protein Atlas, hepatocyte RNA ENSG00000171703 at 57.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 6030 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000171703 and ENSG00000068394.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956, HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# GPKOW functional context, GO:0000398 mRNA splicing, via spliceosome (IMP, PMID 25296192).
# Assume one occupied GPKOW equivalent is unavailable for phosphorylation of the free
# splicing factor (GpkowResponse.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TCEA2", "GPKOW", existing, nuclear=True, ncpm=57.2,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
