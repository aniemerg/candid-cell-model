"""Reversible JMJD6 contact with the existing NAA50 pool."""
from cellmodel import T, U
from runs.contributions.l03_naa50 import active as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 JMJD6 Q6NYC1 and NAA50 Q9GZZ1.
# JMJD6 localization, GO:0005737 cytoplasm (IDA, PMID 24498420).
# NAA50 localization, GO:0005737 cytoplasm (IDA, PMID 16507339).
# Human Protein Atlas, hepatocyte RNA ENSG00000070495 at 11.5 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 6413 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000070495 and ENSG00000121579.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956, HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# NAA50 functional context, GO:0006474 N-terminal protein amino acid acetylation (IDA, PMID
# 21900231).
# Assume one occupied NAA50 equivalent is unavailable for recruitment to the NatA/HYPK core
# (NatEAssociation.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "JMJD6", "NAA50", existing, nuclear=False, ncpm=11.5,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
