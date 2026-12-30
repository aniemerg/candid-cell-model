"""Human CAMKK1 (Q8N5S9) competes for NatB, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 201, human A-431 control.
The reported corrected fraction is 100% for the NatB substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000004660, hepatocytes 0.6 nCPM.
Assume a mean wait of 505/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l07_natb import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "CAMKK1", active, baseline=0.6 * U / 1_000_000, existing=True,
    completion=(400 / 505) / T, encounter=2 / (U * T), half=0.25 * U,
    off=0.1 / T, turnover=4 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
