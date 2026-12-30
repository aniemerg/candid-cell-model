"""Human FIBP (O43427) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB O43427 reports N-acetylthreonine after initiator removal.
Site evidence, PMID 19369195. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000172500, hepatocytes 41.8 nCPM.
Assume a common completion delay of 1 T.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "FIBP", active, baseline=41.8 * U / 1_000_000, existing=False,
    completion=1 / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
