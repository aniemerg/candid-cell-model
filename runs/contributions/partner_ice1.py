"""Reversible ICE1 contact with the existing ELL pool."""
from cellmodel import T, U
from runs.contributions.l07_ell_sec import ell as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 ICE1 Q9Y2F5 and ELL P55199.
# ICE1 localization, GO:0005654 nucleoplasm (IDA).
# ELL localization, GO:0005654 nucleoplasm (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000164151 at 29.8 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 22195968, PMID 23932780.
# ICE1 recruits ELL in the little elongation complex. ELL can also take part in other
# transcription assemblies.
# ELL functional context, GO:0032968 positive regulation of transcription elongation by RNA
# polymerase II (IMP, PMID 23932780).
# Assume one occupied ELL equivalent is unavailable for recruitment to paused RNA
# polymerase II (EllContact.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "ICE1", "ELL", existing, nuclear=True, ncpm=29.8,
    association=0.25 / (U * T), release=1 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
