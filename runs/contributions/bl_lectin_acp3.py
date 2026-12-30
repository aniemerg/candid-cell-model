"""Human ACP3 (P15309) enters shared glycan processing.

UniProt, PMID 10639192, PMID 12525165, PMID 38341922.
Track one site of 3 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_acp3 import client
from runs.lectin_residence import passage


course = passage(
    "ACP3", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
