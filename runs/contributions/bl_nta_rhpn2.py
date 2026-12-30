"""Human RHPN2 (Q8IUC4) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 1086, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000131941, hepatocytes 39.1 nCPM.
Assume a mean wait of 686/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RHPN2", active, baseline=39.1 * U / 1_000_000, existing=True,
    completion=(400 / 686) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
