"""Reversible RBM38 contact with the existing HNRNPH1 pool."""
from cellmodel import T, U
from runs.contributions.l04_hnrnph1 import hn as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 RBM38 Q9H0Z9 and HNRNPH1 P31943.
# RBM38 localization, GO:0005634 nucleus (IDA, PMID 17050675).
# HNRNPH1 localization, GO:0005634 nucleus (IDA, PMID 24910439).
# Human Protein Atlas, hepatocyte RNA ENSG00000132819 at 6.1 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 36961 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000132819 and ENSG00000169045.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# HNRNPH1 functional context, GO:0043484 regulation of RNA splicing (IDA, PMID 16946708).
# Assume one occupied HNRNPH1 equivalent is unavailable for formation of the HNRNPF/HNRNPH1
# pair (CapPartner.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "RBM38", "HNRNPH1", existing, nuclear=True, ncpm=6.1,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
