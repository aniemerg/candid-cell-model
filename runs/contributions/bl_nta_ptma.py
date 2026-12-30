"""Human PTMA (P06454) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 1035, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000187514, hepatocytes 1251.4 nCPM.
Assume a mean wait of 111/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "PTMA", active, baseline=1251.4 * U / 1_000_000, existing=True,
    completion=(400 / 111) / T, encounter=4 / (U * T), half=0.25 * U,
    off=0.1 / T, turnover=4 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
