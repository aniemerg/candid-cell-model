"""Human ZNF316 (A6NFI3) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB A6NFI3 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19369195, 20068231, 21406692. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000205903, hepatocytes 19.8 nCPM.
Assume a mean wait of 1004/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "ZNF316", active, baseline=19.8 * U / 1_000_000, existing=True,
    completion=(400 / 1004) / T, encounter=4 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
