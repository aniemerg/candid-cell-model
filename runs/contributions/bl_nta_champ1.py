"""Human CHAMP1 (Q96JM3) competes for NatB, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 249, human A-431 control.
The reported corrected fraction is 100% for the NatB substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000198824, hepatocytes 23.4 nCPM.
Assume a mean wait of 812/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l07_natb import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "CHAMP1", active, baseline=23.4 * U / 1_000_000, existing=False,
    completion=(400 / 812) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
