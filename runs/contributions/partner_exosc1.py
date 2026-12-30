"""Reversible EXOSC1 contact with the existing ASB9 pool."""
from cellmodel import T, U
from runs.contributions.l09_asb9 import adaptor as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 EXOSC1 Q9Y3B2 and ASB9 Q96DX5.
# EXOSC1 localization, GO:0005829 cytosol (IDA, PMID 20531386).
# ASB9 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000171311 at 33.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 16696 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000171311 and ENSG00000102048.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# ASB9 functional context, GO:0016567 protein ubiquitination (IDA, PMID 17148442).
# Assume one occupied ASB9 equivalent is unavailable for recruitment to the elongin B/C
# pair (ElonginExchange.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "EXOSC1", "ASB9", existing, nuclear=False, ncpm=33.9,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
