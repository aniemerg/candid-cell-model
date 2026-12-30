"""Human TOE1 (Q96GM8) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q96GM8 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000132773, hepatocytes 6 nCPM.
Assume a common completion delay of 1 T.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "TOE1", active, baseline=6 * U / 1_000_000, existing=True,
    completion=1 / T, encounter=2 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
