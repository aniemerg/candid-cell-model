"""Human ARFIP1 (P53367) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB P53367 reports N-acetylalanine after initiator removal.
Site evidence, PMID 20068231, 21406692, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 137, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000164144, hepatocytes 40.7 nCPM.
Assume a mean wait of 373/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "ARFIP1", active, baseline=40.7 * U / 1_000_000, existing=True,
    completion=(400 / 373) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.025 / T,
)
parts = client.parts
start = client.start
