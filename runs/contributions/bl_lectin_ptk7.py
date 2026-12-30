"""Human PTK7 (Q13308) enters shared glycan processing.

UniProt, PMID 12754519, PMID 19159218, PMID 19349973.
Track one site of 11 reported. Use the glycan-bearing endpoint after the selected PDI exchanges.
Adams et al., eLife 63997, Figure 2 source data row 40 (CC BY 4.0).
https://doi.org/10.7554/eLife.63997
Human HEK-derived samples. Average reported enrichments of
5.7624 for UGGT1 and 1.3155 for UGGT2.
Use the threefold screen as a conditional substrate assignment only.
Leave the eligible fraction and binding kinetics unresolved.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_fold_ptk7 import folding
from runs.lectin_residence import passage


course = passage(
    "PTK7", folding.endpoints[1], route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(1,), rebind=0.25 / (U * T),
)
parts = course.parts
start = course.start
