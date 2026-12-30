"""Human NDRG2 (Q9UN36) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q9UN36 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000165795, hepatocytes 273.1 nCPM.
Assume a common completion delay of 1 T.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "NDRG2", active, baseline=273.1 * U / 1_000_000, existing=True,
    completion=1 / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
