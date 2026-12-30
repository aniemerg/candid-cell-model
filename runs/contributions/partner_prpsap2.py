"""Reversible PRPSAP2 contact with the existing PRPS1 pool."""
from cellmodel import T, U
from runs.contributions.l01_rbks import prps1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PRPSAP2 O60256 and PRPS1 P60891.
# PRPSAP2 localization, GO:0005737 cytoplasm (IBA).
# PRPS1 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000141127 at 30.4 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 42607 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000141127 and ENSG00000147224.
# IntAct reciprocal human pair under HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# PRPS1 functional context, GO:0004749 ribose phosphate diphosphokinase activity (IDA, PMID
# 16939420).
# Assume one occupied PRPS1 equivalent is unavailable for phosphorylation of a competent
# PRPS1 site (PrpsDisassembly.competent) until release.
# Count accessible competent sites. No full oligomer stoichiometry is assigned.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PRPSAP2", "PRPS1", existing, nuclear=False, ncpm=30.4,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
