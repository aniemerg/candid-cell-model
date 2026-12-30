"""Human MCM4 (P33991) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P33991 reports N-acetylserine after initiator removal.
Site evidence, PMID 20068231, 21406692, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 356, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000104738, hepatocytes 4.4 nCPM.
Assume a mean wait of 863/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "MCM4", active, baseline=4.4 * U / 1_000_000, existing=True,
    completion=(400 / 863) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
