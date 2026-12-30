"""Human CEMIP2 (Q9UHN6) enters shared glycan processing.

Cherepanova et al. PMID 31296534 Table S1.
Track one site of 7 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_cemip2 import client
from runs.lectin_residence import passage


course = passage(
    "CEMIP2", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=1 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
