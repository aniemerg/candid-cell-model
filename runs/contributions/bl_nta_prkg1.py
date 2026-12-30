"""Human PRKG1 (Q13976) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q13976 reports N-acetylserine after initiator removal.
Site evidence, PMID 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000185532, hepatocytes 1.7 nCPM.
Assume a mean wait of 671/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "PRKG1", active, baseline=1.7 * U / 1_000_000, existing=True,
    completion=(400 / 671) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
