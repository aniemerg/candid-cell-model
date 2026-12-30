"""Reversible PGPEP1 contact with the existing UBE2E3 pool."""
from cellmodel import T, U
from runs.contributions.l09_ube2e3 import idle as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PGPEP1 Q9NXJ5 and UBE2E3 Q969T4.
# PGPEP1 localization, UniProtKB cytoplasm (reviewed).
# UBE2E3 localization, GO:0005829 cytosol (TAS).
# Human Protein Atlas, hepatocyte RNA ENSG00000130517 at 93.4 nCPM. A relative template
# input only.
# HI-union binary map, PMID 32296183, row 35437 of
# https://interactome-atlas.org/data/HI-union.tsv for ENSG00000130517 and ENSG00000170035.
# UBE2E3 functional context, GO:0006513 protein monoubiquitination (IDA, PMID 27237050).
# Assume one occupied UBE2E3 equivalent is unavailable for acceptance of ubiquitin from
# UBA1 (E2Exchange.acceptor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PGPEP1", "UBE2E3", existing, nuclear=False, ncpm=93.4,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
