"""Human RPA3 (P35244) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P35244 reports N-acetylvaline after initiator removal.
Site evidence, PMID 19413330, 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 1076, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000106399, hepatocytes 168.6 nCPM.
Assume a common completion delay of 1 T.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "RPA3", active, baseline=168.6 * U / 1_000_000, existing=True,
    completion=1 / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
