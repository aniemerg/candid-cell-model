"""Reversible NUDT16L1 contact with the existing HNRNPF pool."""
from cellmodel import T, U
from runs.contributions.l04_hnrnpf import f as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 NUDT16L1 Q9BRJ7 and HNRNPF P52597.
# NUDT16L1 localization, GO:0005634 nucleus (IDA, PMID 28241136).
# HNRNPF localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000168101 at 47.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 54812 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000168101 and ENSG00000169813.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# HNRNPF functional context, GO:0043484 regulation of RNA splicing (IDA, PMID 20526337).
# Assume one occupied HNRNPF equivalent is unavailable for formation of the HNRNPF/HNRNPH1
# pair (CapPartner.cap) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "NUDT16L1", "HNRNPF", existing, nuclear=True, ncpm=47.5,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
