"""Reversible CEP57L1 contact with the existing CEP44 pool."""
from cellmodel import T, U
from runs.contributions.l12_cep44 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 CEP57L1 Q8IYX8 and CEP44 Q9C0F1.
# CEP57L1 localization, UniProtKB cytoplasm (reviewed).
# CEP44 localization, UniProtKB cytoplasm (reviewed).
# Human Protein Atlas, hepatocyte RNA ENSG00000183137 at 17.7 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 52136 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000183137 and ENSG00000164118.
# CEP44 functional context, GO:0007099 centriole replication (IDA, PMID 32060285).
# Assume one occupied CEP44 equivalent is unavailable for recruitment to an open centriole
# wall site (WallRecruitment.free) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "CEP57L1", "CEP44", existing, nuclear=False, ncpm=17.7,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
