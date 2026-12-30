"""Human RIMOC1 (A6NDU8) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB A6NDU8 reports N-acetylalanine after initiator removal.
Site evidence, PMID 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 1428, human A-431 control.
The reported corrected fraction is 99.6% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000205765, hepatocytes 25.6 nCPM.
Assume a common completion delay of 1 T.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RIMOC1", active, baseline=25.6 * U / 1_000_000, existing=False,
    completion=1 / T, encounter=2 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
