"""Human TCEANC2 (Q96MN5) competes for NatB, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 1308, human A-431 control.
The reported corrected fraction is 100% for the NatB substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000116205, hepatocytes 8.9 nCPM.
Assume a mean wait of 208/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l07_natb import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "TCEANC2", active, baseline=8.9 * U / 1_000_000, existing=True,
    completion=(400 / 208) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
