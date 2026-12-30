"""Reversible UBAP2 contact with the existing TFG pool."""
from cellmodel import T, U
from runs.contributions.l01b_tfg_exit_site import mobile as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 UBAP2 Q5T6F2 and TFG Q92734.
# UBAP2 localization, GO:0005737 cytoplasm (EXP, PMID 27121050).
# TFG localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000137073 at 40.3 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 27048 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000137073 and ENSG00000114354.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# TFG functional context, GO:0006888 endoplasmic reticulum to Golgi vesicle-mediated
# transport (IMP, PMID 21478858).
# Assume one occupied TFG equivalent is unavailable for organization of a COPII exit site
# (ExitSiteLicensing.mobile) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "UBAP2", "TFG", existing, nuclear=False, ncpm=40.3,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
