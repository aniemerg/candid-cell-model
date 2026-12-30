"""Human SPTBN2 (O15020) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB O15020 reports N-acetylserine after initiator removal.
Site evidence, PMID 20068231. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000173898, hepatocytes 51.1 nCPM.
Assume a mean wait of 2390/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "SPTBN2", active, baseline=51.1 * U / 1_000_000, existing=True,
    completion=(400 / 2390) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
