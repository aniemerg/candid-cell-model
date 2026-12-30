"""Human S100A3 (P33764) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P33764 reports N-acetylalanine after initiator removal.
Site evidence, PMID 12470658. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000188015, hepatocytes 0 nCPM. A reported zero sets only this scenario.
Assume a mean wait of 101/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "S100A3", active, baseline=0 * U / 1_000_000, existing=True,
    completion=(400 / 101) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
