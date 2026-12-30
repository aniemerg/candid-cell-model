"""Human CAP1 (Q01518) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q01518 reports N-acetylalanine after initiator removal.
Site evidence, PMID 12665801, 19413330, 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 96, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000131236, hepatocytes 84.9 nCPM.
Assume a mean wait of 475/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "CAP1", active, baseline=84.9 * U / 1_000_000, existing=True,
    completion=(400 / 475) / T, encounter=1 / (U * T), half=1 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
