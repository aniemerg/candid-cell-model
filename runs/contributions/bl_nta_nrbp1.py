"""Human NRBP1 (Q9UHY1) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q9UHY1 reports N-acetylserine after initiator removal.
Site evidence, PMID 19413330, 20068231, 21406692, 22223895. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).

Human Protein Atlas, ENSG00000115216, hepatocytes 51.7 nCPM.
Assume a common completion delay of 1 T.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "NRBP1", active, baseline=51.7 * U / 1_000_000, existing=True,
    completion=1 / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
