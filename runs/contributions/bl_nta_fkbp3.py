"""Human FKBP3 (Q00688) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q00688 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22814378, 25944712. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 848, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000100442, hepatocytes 111.2 nCPM.
Assume a common completion delay of 1 T.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "FKBP3", active, baseline=111.2 * U / 1_000_000, existing=True,
    completion=1 / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
