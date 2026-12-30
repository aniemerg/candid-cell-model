"""Reversible ZBTB10 contact with the existing UTP25 pool."""
from cellmodel import T, U
from runs.contributions.l06_utp25 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZBTB10 Q96DT7 and UTP25 Q68CQ4.
# ZBTB10 localization, GO:0005654 nucleoplasm (IDA).
# UTP25 localization, GO:0005730 nucleolus (IDA, PMID 23357851).
# Human Protein Atlas, hepatocyte RNA ENSG00000205189 at 48.1 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 29197 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000205189 and ENSG00000117597.
# UTP25 functional context, GO:0019843 rRNA binding (IBA).
# Assume one occupied UTP25 equivalent is unavailable for incorporation into the U3
# precursor (Utp25Recruitment.protein) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZBTB10", "UTP25", existing, nuclear=True, ncpm=48.1,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
