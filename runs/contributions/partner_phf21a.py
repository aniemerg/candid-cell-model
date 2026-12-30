"""Reversible PHF21A contact with the existing SP3 pool."""
from cellmodel import T, U
from runs.contributions.l05_sp3 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PHF21A Q96BD5 and SP3 Q02447.
# PHF21A localization, GO:0005654 nucleoplasm (IDA).
# SP3 localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000135365 at 24.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 38697 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000135365 and ENSG00000172845.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# SP3 functional context, GO:0000981 DNA-binding transcription factor activity, RNA
# polymerase II-specific (IBA).
# Assume one occupied SP3 equivalent is unavailable for binding to an acetylated CCND1
# promoter (CyclinSp3.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PHF21A", "SP3", existing, nuclear=True, ncpm=24.9,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
