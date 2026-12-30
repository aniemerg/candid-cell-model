"""Human XPA (P23025) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P23025 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 350, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000136936, hepatocytes 64.6 nCPM.
Assume a mean wait of 273/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "XPA", active, baseline=64.6 * U / 1_000_000, existing=True,
    completion=(400 / 273) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
