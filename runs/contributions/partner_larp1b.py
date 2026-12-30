"""Reversible LARP1B contact with the existing RABIF pool."""
from cellmodel import T, U
from runs.contributions.l01_rabif import factor as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 LARP1B Q659C4 and RABIF P47224.
# LARP1B localization, GO:0005829 cytosol (IBA).
# RABIF localization, GO:0005829 cytosol (IBA).
# Human Protein Atlas, hepatocyte RNA ENSG00000138709 at 283.9 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 41114 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000138709 and ENSG00000183155.
# RABIF functional context, GO:0006892 post-Golgi vesicle-mediated transport (IBA).
# Assume one occupied RABIF equivalent is unavailable for capture of nucleotide-free RAB8A
# (Holdase.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "LARP1B", "RABIF", existing, nuclear=False, ncpm=283.9,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
