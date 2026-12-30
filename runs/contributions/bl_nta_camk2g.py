"""Human CAMK2G (Q13555) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 203, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000148660, hepatocytes 21 nCPM.
Assume a mean wait of 558/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "CAMK2G", active, baseline=21 * U / 1_000_000, existing=True,
    completion=(400 / 558) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
