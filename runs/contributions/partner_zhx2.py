"""Reversible ZHX2 contact with the existing ZHX1 pool."""
from cellmodel import T, U
from runs.contributions.l07_zhx1 import chain as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZHX2 Q9Y6X8 and ZHX1 Q9UKY1.
# ZHX2 localization, GO:0005634 nucleus (IDA, PMID 17056598).
# ZHX1 localization, GO:0005634 nucleus (IDA, PMID 17056598).
# Human Protein Atlas, hepatocyte RNA ENSG00000178764 at 95 nCPM. A relative template input
# only.
# Pair-specific UniProtKB subunit evidence, PMID 12741956.
# ZHX1 functional context, GO:0003700 DNA-binding transcription factor activity (IDA, PMID
# 12237128).
# Assume one occupied ZHX1 equivalent is unavailable for ZHX1 homodimerization
# (ZhxPair.chain) until release.
# Track heterodimer occupancy without assigning transcriptional output to it.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZHX2", "ZHX1", existing, nuclear=True, ncpm=95.0,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
