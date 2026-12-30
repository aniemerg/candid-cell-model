"""Human RPRD2 (Q5VT52) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q5VT52 reports N-acetylalanine after initiator removal.
Site evidence, PMID 25489052. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000163125, hepatocytes 68.7 nCPM.
Assume a mean wait of 1461/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RPRD2", active, baseline=68.7 * U / 1_000_000, existing=True,
    completion=(400 / 1461) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
