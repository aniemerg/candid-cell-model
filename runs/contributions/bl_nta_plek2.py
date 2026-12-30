"""Human PLEK2 (Q9NYT0) competes for NatB, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 898, human A-431 control.
The reported corrected fraction is 100% for the NatB substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000100558, hepatocytes 12.1 nCPM.
Assume a mean wait of 353/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l07_natb import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "PLEK2", active, baseline=12.1 * U / 1_000_000, existing=False,
    completion=(400 / 353) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
