"""Reversible HTATSF1 contact with the existing SF3B1 pool."""
from cellmodel import T, U
from runs.contributions.l04_sf3b1 import sf3b1 as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 HTATSF1 O43719 and SF3B1 O75533.
# HTATSF1 localization, GO:0005654 nucleoplasm (IDA).
# SF3B1 localization, GO:0005634 nucleus (IDA, PMID 18559850).
# Human Protein Atlas, hepatocyte RNA ENSG00000102241 at 24.9 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 30567737.
# SF3B1 functional context, GO:0045945 positive regulation of transcription by RNA
# polymerase III (IDA, PMID 16603771).
# Assume one occupied SF3B1 equivalent is unavailable for SF3B core assembly with PHF5A,
# SF3B3 and SF3B5 (Sf3bCoreAssembly.scaffold) until release.
# The documented contact is in a 17S U2 particle. Earlier capture is hypothetical.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "HTATSF1", "SF3B1", existing, nuclear=True, ncpm=24.9,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
