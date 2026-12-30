"""Reversible PHF12 contact with the existing HDAC2 pool."""
from cellmodel import T, U
from runs.contributions.l07_hdac2 import free as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 PHF12 Q96QT6 and HDAC2 Q92769.
# PHF12 localization, GO:0005634 nucleus (IDA, PMID 11390640).
# HDAC2 localization, GO:0005634 nucleus (IDA, PMID 18347167).
# Human Protein Atlas, hepatocyte RNA ENSG00000109118 at 20.2 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 37137925.
# The PHF12 and HDAC2 interface is reported in the SIN3B complex. A soluble subassembly is
# hypothetical.
# HDAC2 functional context, GO:0004407 histone deacetylase activity (IDA, PMID 16642021).
# Assume one occupied HDAC2 equivalent is unavailable for recruitment to the
# SUMO-CREBBP/DAXX complex (DaxxRecruitment.partner) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "PHF12", "HDAC2", existing, nuclear=True, ncpm=20.2,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
