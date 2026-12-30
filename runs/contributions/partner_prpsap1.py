"""Reversible PRPSAP1 contact with the existing PRPS1 pool."""
from cellmodel import T, U
from runs.contributions.l01_rbks import prps1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PRPSAP1 Q14558 and PRPS1 P60891.
# PRPSAP1 localization, GO:0005737 cytoplasm (IBA).
# PRPS1 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000161542 at 49.6 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 45573 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000161542 and ENSG00000147224.
# IntAct reciprocal human pair under HI-II-14 PMID 25416956, HuRI PMID 32296183.
# These identifiers can describe the same binary observation.
# PRPS1 functional context, GO:0004749 ribose phosphate diphosphokinase activity (IDA, PMID
# 16939420).
# Assume one occupied PRPS1 equivalent is unavailable for phosphorylation of a competent
# PRPS1 site (PrpsDisassembly.competent) until release.
# Count accessible competent sites. No full oligomer stoichiometry is assigned.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PRPSAP1", "PRPS1", existing, nuclear=False, ncpm=49.6,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
