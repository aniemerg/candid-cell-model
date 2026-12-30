"""Human MCM5 (P33992) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P33992 reports N-acetylserine after initiator removal.
Site evidence, PMID 19413330, 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000100297, hepatocytes 5.2 nCPM.
Assume a mean wait of 734/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "MCM5", active, baseline=5.2 * U / 1_000_000, existing=True,
    completion=(400 / 734) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
