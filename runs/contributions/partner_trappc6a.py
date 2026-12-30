"""Reversible TRAPPC6A contact with the existing SCOC pool."""
from cellmodel import T, U
from runs.contributions.l11_scoc import monomer as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TRAPPC6A O75865 and SCOC Q9UIL1.
# TRAPPC6A localization, GO:0005829 cytosol (TAS).
# SCOC localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000007255 at 103.2 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 945 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000007255 and ENSG00000153130.
# SCOC functional context, GO:0016239 positive regulation of macroautophagy (IDA, PMID
# 22354037).
# Assume one occupied SCOC equivalent is unavailable for SCOC homodimerization
# (ShortCoil.monomer) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TRAPPC6A", "SCOC", existing, nuclear=False, ncpm=103.2,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
