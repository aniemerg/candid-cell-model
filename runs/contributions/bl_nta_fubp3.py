"""Human FUBP3 (Q96I24) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q96I24 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000107164, hepatocytes 91.4 nCPM.
Assume a mean wait of 572/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "FUBP3", active, baseline=91.4 * U / 1_000_000, existing=True,
    completion=(400 / 572) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
