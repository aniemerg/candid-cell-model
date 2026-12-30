"""Human SMPDL3A (Q92484) enters shared glycan processing.

UniProt, PMID 19159218, PMID 26783088, PMID 28104755.
Track one site of 6 reported. Use the glycan-bearing endpoint after the selected PDI exchanges.
Model one passage only. No re-entry is inferred from glycosylation alone.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_fold_smpdl3a import folding
from runs.lectin_residence import passage


course = passage(
    "SMPDL3A", folding.endpoints[1], route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(), rebind=0 / (U * T),
)
parts = course.parts
start = course.start
