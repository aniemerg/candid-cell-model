"""Human GUCY2C (P25092) enters shared glycan processing.

UniProt, PMID 23269669.
Track one site of 8 reported. Assume a lectin-accessible site after the first glucose removal.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_gucy2c import client
from runs.lectin_residence import passage


course = passage(
    "GUCY2C", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=1 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
