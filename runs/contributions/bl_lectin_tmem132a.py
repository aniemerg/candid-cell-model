"""Human TMEM132A (Q24JP5) enters shared glycan processing.

Cherepanova et al. PMID 31296534 Table S1.
Track one site of 3 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume retention as a local ER cohort.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_tmem132a import client
from runs.lectin_residence import passage


course = passage(
    "TMEM132A", client.processed, route="local", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
