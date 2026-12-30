"""Reversible EAF1 contact with the existing RYBP pool."""
from cellmodel import T, U
from runs.contributions.l07_rybp import rybp as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 EAF1 Q96JC9 and RYBP Q8N488.
# EAF1 localization, GO:0005654 nucleoplasm (TAS).
# RYBP localization, GO:0005634 nucleus (IDA, PMID 27060496).
# Human Protein Atlas, hepatocyte RNA ENSG00000144597 at 38.6 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 44187 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000144597 and ENSG00000163602.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# RYBP functional context, GO:0003714 transcription corepressor activity (TAS, PMID
# 10369680).
# Assume one occupied RYBP equivalent is unavailable for variant PRC1 assembly
# (VariantAssembly.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "EAF1", "RYBP", existing, nuclear=True, ncpm=38.6,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
