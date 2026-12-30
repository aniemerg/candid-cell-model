"""Human HEBP2 (Q9Y5Z4) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q9Y5Z4 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000051620, hepatocytes 670.5 nCPM.
Assume a mean wait of 205/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "HEBP2", active, baseline=670.5 * U / 1_000_000, existing=False,
    completion=(400 / 205) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
