"""Reversible MCM6 contact with the existing ING5 pool."""
from cellmodel import T, U
from runs.contributions.l07_brpf1 import ing5 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 MCM6 Q14566 and ING5 Q8WYH8.
# MCM6 localization, GO:0005634 nucleus (IDA, PMID 16899510).
# ING5 localization, GO:0005634 nucleus (IDA, PMID 18794358).
# Human Protein Atlas, hepatocyte RNA ENSG00000076003 at 4 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 7939 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000076003 and ENSG00000168395.
# ING5 functional context, GO:0140002 histone H3K4me3 reader activity (IDA, PMID 16728974).
# Assume one occupied ING5 equivalent is unavailable for assembly with BRPF1
# (BrpfCapture.partners) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "MCM6", "ING5", existing, nuclear=True, ncpm=4.0,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
