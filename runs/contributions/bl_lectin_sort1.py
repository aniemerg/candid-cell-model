"""Human SORT1 (Q99523) enters shared glycan processing.

UniProt, PMID 16263699, PMID 19122660, PMID 19349973.
Track one site of 6 reported. Use the glycan-bearing endpoint after the selected PDI exchanges.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_fold_sort1 import folding
from runs.lectin_residence import passage


course = passage(
    "SORT1", folding.endpoints[1], route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
