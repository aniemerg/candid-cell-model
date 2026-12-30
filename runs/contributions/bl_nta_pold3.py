"""Human POLD3 (Q15054) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q15054 reports N-acetylalanine after initiator removal.
Site evidence, PMID 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000077514, hepatocytes 10.2 nCPM.
Assume a mean wait of 466/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "POLD3", active, baseline=10.2 * U / 1_000_000, existing=True,
    completion=(400 / 466) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
