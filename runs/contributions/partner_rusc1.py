"""Reversible RUSC1 contact with the existing HNRNPF pool."""
from cellmodel import T, U
from runs.contributions.l04_hnrnpf import f as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 RUSC1 Q9BVN2 and HNRNPF P52597.
# RUSC1 localization, GO:0005634 nucleus (EXP, PMID 15024033).
# HNRNPF localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000160753 at 8.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 50063 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000160753 and ENSG00000169813.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# HNRNPF functional context, GO:0003727 single-stranded RNA binding (IDA, PMID 20526337).
# Assume one occupied HNRNPF equivalent is unavailable for formation of the HNRNPF/HNRNPH1
# pair (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "RUSC1", "HNRNPF", existing, nuclear=True, ncpm=8.3,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
