"""Reversible VPS26A contact with the existing ECPAS pool."""
from cellmodel import T, U
from runs.contributions.l02_ecpas import adapter as existing
from runs.partner_binding import partner


# Reviewed human UniProtKB 2026_04 VPS26A O75436 and ECPAS Q5VYK3.
# VPS26A localization, GO:0005737 cytoplasm (EXP, PMID 15078903).
# ECPAS localization, GO:0005737 cytoplasm (IBA).
# Human Protein Atlas, hepatocyte RNA ENSG00000122958 at 45.8 nCPM. A relative template
# input only.
# Pair-specific UniProtKB subunit evidence, PMID 20682791.
# Reviewed ECPAS links VPS26A to its endosomal partner-binding region. Exclusion of other
# partners is unmeasured.
# ECPAS functional context, GO:0036503 ERAD pathway (IMP, PMID 15496406).
# Assume one occupied ECPAS equivalent is unavailable for docking to the RABEX5/rabaptin
# endosomal complex (EcpasRecruitment.receptor) until release.
# The extent of competition, rate constants and residence times here are assumed.
cohort = partner(
    "VPS26A", "ECPAS", existing, nuclear=False, ncpm=45.8,
    association=0.25 / (U * T), release=2 / T,
    resident=True,
)
parts, start = cohort.parts, cohort.start
free, occupied = cohort.contact.incoming, cohort.contact.occupied
