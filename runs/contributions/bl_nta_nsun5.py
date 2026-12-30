"""Human NSUN5 (Q96P11) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 1042, human A-431 control.
The reported corrected fraction is 32% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000130305, hepatocytes 16.8 nCPM.
Assume a mean wait of 429/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "NSUN5", active, baseline=16.8 * U / 1_000_000, existing=False,
    completion=(400 / 429) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
