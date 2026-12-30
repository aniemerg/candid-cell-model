"""Reversible HAUS1 contact with the existing CEP44 pool."""
from cellmodel import T, U
from runs.contributions.l12_cep44 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 HAUS1 Q96CS2 and CEP44 Q9C0F1.
# HAUS1 localization, GO:0005829 cytosol (IDA).
# CEP44 localization, UniProtKB cytoplasm (reviewed).
# Human Protein Atlas, hepatocyte RNA ENSG00000152240 at 10 nCPM. A relative template input
# only.
# HI-union binary map, PMID 32296183, row 47195 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000152240 and ENSG00000164118.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956.
# These identifiers can describe the same binary observation.
# CEP44 functional context, GO:0008017 microtubule binding (IDA, PMID 32060285).
# Assume one occupied CEP44 equivalent is unavailable for recruitment to an open centriole
# wall site (WallRecruitment.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "HAUS1", "CEP44", existing, nuclear=False, ncpm=10.0,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
