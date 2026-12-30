"""Human RASSF3 (Q86WH2) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q86WH2 reports N-acetylserine after initiator removal.
Site evidence, PMID 19369195. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000153179, hepatocytes 5.5 nCPM.
Assume a mean wait of 238/400 T from the UniProt length.
A rapid encounter transfers acetyl without prolonged enzyme occupancy.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RASSF3", active, baseline=5.5 * U / 1_000_000, existing=True,
    completion=(400 / 238) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0 / T, turnover=0 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
