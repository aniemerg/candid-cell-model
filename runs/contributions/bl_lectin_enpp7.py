"""Human ENPP7 (Q6UWV6) enters shared glycan processing.

UniProt, PMID 15458386, PMID 19159218, PMID 28292932.
Track one site of 5 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_enpp7 import client
from runs.lectin_residence import passage


course = passage(
    "ENPP7", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=1 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
