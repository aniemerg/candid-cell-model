"""Human PLA2G15 (Q8NCC3) enters shared glycan processing.

UniProt, PMID 25727495.
Track one site of 4 reported. Use the glycan-bearing endpoint after the selected PDI exchanges.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_fold_pla2g15 import folding
from runs.lectin_residence import passage


course = passage(
    "PLA2G15", folding.endpoints[1], route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
