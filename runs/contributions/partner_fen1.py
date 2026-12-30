"""Reversible FEN1 contact with the existing WDR4 pool."""
from cellmodel import T, U
from runs.contributions.l06_wdr4 import reader as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 FEN1 P39748 and WDR4 P57081.
# FEN1 localization, GO:0005634 nucleus (IDA, PMID 12427278).
# WDR4 localization, GO:0005634 nucleus (IDA, PMID 15861136).
# Human Protein Atlas, hepatocyte RNA ENSG00000168496 at 0.1 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 26751069.
# WDR4 functional context, GO:0106004 tRNA (guanine-N7)-methylation (IDA, PMID 36599982).
# Assume one occupied WDR4 equivalent is unavailable for assembly of the METTL1/WDR4 writer
# (WriterAssembly.reader) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "FEN1", "WDR4", existing, nuclear=True, ncpm=0.1,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
