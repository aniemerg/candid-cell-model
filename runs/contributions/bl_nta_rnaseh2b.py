"""Human RNASEH2B (Q5TBB1) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q5TBB1 reports N-acetylalanine after initiator removal.
Site evidence, PMID 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000136104, hepatocytes 21.9 nCPM.
Assume a mean wait of 312/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RNASEH2B", active, baseline=21.9 * U / 1_000_000, existing=False,
    completion=(400 / 312) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
