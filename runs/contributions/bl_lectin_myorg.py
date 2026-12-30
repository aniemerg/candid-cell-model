"""Human MYORG (Q6NSJ0) enters shared glycan processing.

UniProt, PMID 36129849.
Track one site of 6 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume retention as a local ER cohort.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_myorg import client
from runs.lectin_residence import passage


course = passage(
    "MYORG", client.processed, route="local", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
