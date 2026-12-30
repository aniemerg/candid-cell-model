"""Reversible HMBOX1 contact with the existing GNL3L pool."""
from cellmodel import T, U
from runs.contributions.l04_gnl3l import active as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 HMBOX1 Q6NT76 and GNL3L Q9NVN8.
# HMBOX1 localization, GO:0005634 nucleus (IDA, PMID 19757162).
# GNL3L localization, GO:0005730 nucleolus (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000147421 at 43.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 35116 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000147421 and ENSG00000130119.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# GNL3L functional context, GO:1904816 positive regulation of protein localization to
# chromosome, telomeric region (IDA, PMID 19487455).
# Assume one occupied GNL3L equivalent is unavailable for binding to a pre-60S ribosomal
# particle (Gnl3lProcessing.active) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "HMBOX1", "GNL3L", existing, nuclear=True, ncpm=43.3,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
