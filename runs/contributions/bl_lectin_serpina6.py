"""Human SERPINA6 (P08185) enters shared glycan processing.

UniProt, PMID 14760718, PMID 16335952, PMID 19159218.
Track one site of 4 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_serpina6 import client
from runs.lectin_residence import passage


course = passage(
    "SERPINA6", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
