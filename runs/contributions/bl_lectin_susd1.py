"""Human SUSD1 (Q6UWL2) enters shared glycan processing.

UniProt, PMID 16263699.
Track one site of 4 reported. Assume a lectin-accessible site after the first glucose removal.
Adams et al., eLife 63997, Figure 2 source data row 29 (CC BY 4.0).
https://doi.org/10.7554/eLife.63997
Human HEK-derived samples. Average reported enrichments of
6.8248 for UGGT1 and 2.0234 for UGGT2.
Use the threefold screen as a conditional substrate assignment only.
Leave the eligible fraction and binding kinetics unresolved.
Leave the location unresolved after the lectin window.
All rate choices are assumptions. See runs.lectin_residence.
"""
from cellmodel import T, U
from runs.contributions.bl_ost_susd1 import client
from runs.lectin_residence import passage


course = passage(
    "SUSD1", client.processed, route="unresolved", encounter=1 / (U * T),
    trim=1 / T, release=1 / T, final_cut=1 / (U * T),
    bypass=0.5 / T, paralogs=(1,), rebind=0.25 / (U * T),
)
parts = course.parts
start = course.start
