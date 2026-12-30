"""Reversible TEPSIN contact with the existing TRAPPC2 pool."""
from cellmodel import T, U
from runs.contributions.l11_trappiii import sedlin as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TEPSIN Q96N21 and TRAPPC2 P0DI81.
# TEPSIN localization, GO:0005737 cytoplasm (IDA, PMID 22472443).
# TRAPPC2 localization, GO:0005737 cytoplasm (EXP, PMID 20498720).
# Human Protein Atlas, hepatocyte RNA ENSG00000167302 at 7.2 nCPM. A relative template
# input only.
# Reviewed human UniProtKB Q96N21 records direct AP-4 adaptor association, PMID 26542808.
# HI-union binary map, PMID 32296183, row 54246 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000167302 and ENSG00000196459.
# TRAPPC2 functional context, GO:0006888 endoplasmic reticulum to Golgi vesicle-mediated
# transport (IBA).
# Assume one occupied TRAPPC2 equivalent is unavailable for incorporation into a TRAPPIII
# precursor (SedlinAssembly.first) until release.
# A binary intermediate could also be productive. This approximation resolves only free
# availability.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TEPSIN", "TRAPPC2", existing, nuclear=False, ncpm=7.2,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
