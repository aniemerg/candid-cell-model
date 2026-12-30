"""Human NUDCD1 (Q96RS6) competes for NatB, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 831, human A-431 control.
The reported corrected fraction is 100% for the NatB substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000120526, hepatocytes 16 nCPM.
Assume a mean wait of 583/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l07_natb import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "NUDCD1", active, baseline=16 * U / 1_000_000, existing=True,
    completion=(400 / 583) / T, encounter=2 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
