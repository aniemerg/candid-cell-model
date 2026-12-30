"""Reversible PUF60 contact with the existing SAP30BP pool."""
from cellmodel import T, U
from runs.contributions.l04_ccnl2 import activator as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PUF60 Q9UHX1 and SAP30BP Q9UHR5.
# PUF60 localization, GO:0005654 nucleoplasm (IDA).
# SAP30BP localization, GO:0005634 nucleus (IDA, PMID 15496587).
# Human Protein Atlas, hepatocyte RNA ENSG00000179950 at 5 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 50406 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000179950 and ENSG00000161526.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# SAP30BP functional context, GO:0048024 regulation of mRNA splicing, via spliceosome (IDA,
# PMID 38059508).
# Assume one occupied SAP30BP equivalent is unavailable for assembly with cyclin L and
# CDK11A (CyclinLAssembly.activator) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PUF60", "SAP30BP", existing, nuclear=True, ncpm=5.0,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
