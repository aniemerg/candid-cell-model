"""Reversible TLK2 contact with the existing ASF1A pool."""
from cellmodel import T, U
from runs.contributions.l02_asf1a import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 TLK2 Q86UE8 and ASF1A Q9Y294.
# TLK2 localization, GO:0005634 nucleus (IDA, PMID 10455159).
# ASF1A localization, GO:0005634 nucleus (IDA).
# Human Protein Atlas, hepatocyte RNA ENSG00000146872 at 34.1 nCPM. A relative template
# input only.
# Primary interaction evidence, PMID 35136069.
# The human ASF1A binding study supports competition between TLK2 and histone H3.1
# fragments. Whole-chain occupancy is an assumption. Keep phosphorylation outside this
# contact.
# ASF1A functional context, GO:0140713 histone chaperone activity (IDA, PMID 10759893).
# Assume one occupied ASF1A equivalent is unavailable for histone H3.1/H4 loading for
# transfer to CAF-1 (AsfOneALoading.factor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "TLK2", "ASF1A", existing, nuclear=True, ncpm=34.1,
    association=0.25 / (U * T), release=1 / T,
    resident=False,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
