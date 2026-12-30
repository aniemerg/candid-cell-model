"""Human MORC2 (Q9Y6X9) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q9Y6X9 reports N-acetylalanine after initiator removal.
Site evidence, PMID 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 764, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000133422, hepatocytes 13.9 nCPM.
Assume a mean wait of 1032/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "MORC2", active, baseline=13.9 * U / 1_000_000, existing=True,
    completion=(400 / 1032) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
