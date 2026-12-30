"""Human THOC7 (Q6I9Y2) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q6I9Y2 reports N-acetylglycine after initiator removal.
Site evidence, PMID 19413330, 25489052. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 1288, human A-431 control.
The reported corrected fraction is 96% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000163634, hepatocytes 82.9 nCPM.
Assume a mean wait of 204/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "THOC7", active, baseline=82.9 * U / 1_000_000, existing=True,
    completion=(400 / 204) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
