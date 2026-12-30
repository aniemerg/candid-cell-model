"""Reversible ZHX3 contact with the existing ZHX1 pool."""
from cellmodel import T, U
from runs.contributions.l07_zhx1 import chain as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ZHX3 Q9H4I2 and ZHX1 Q9UKY1.
# ZHX3 localization, GO:0005634 nucleus (IDA, PMID 12659632).
# ZHX1 localization, GO:0005634 nucleus (IDA, PMID 17056598).
# Human Protein Atlas, hepatocyte RNA ENSG00000174306 at 153 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 12659632.
# ZHX1 functional context, GO:0003700 DNA-binding transcription factor activity (IDA, PMID
# 12237128).
# Assume one occupied ZHX1 equivalent is unavailable for ZHX1 homodimerization
# (ZhxPair.chain) until release.
# Track heterodimer occupancy without assigning transcriptional output to it.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ZHX3", "ZHX1", existing, nuclear=True, ncpm=153.0,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
