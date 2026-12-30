"""Human FUCA2 (Q9BTY2) enters shared glycan processing.

UniProt, PMID 19159218.
Track one site of 2 reported. Assume a lectin-accessible site after the first glucose removal.
Adams et al., eLife 63997, Figure 2 source data row 16 (CC BY 4.0).
https://doi.org/10.7554/eLife.63997
Human HEK-derived samples. Average reported enrichments of
8.1908 for UGGT1 and 5.6784 for UGGT2.
Use the threefold screen as a conditional substrate assignment only.
Leave the eligible fraction and binding kinetics unresolved.
Assume post-processing access to COPII and a Golgi destination.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_fuca2 import client
from runs.lectin_residence import passage


course = passage(
    "FUCA2", client.processed, route="golgi", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(1, 2), rebind=0.25 / (U * T),
)
parts = course.parts
start = course.start
