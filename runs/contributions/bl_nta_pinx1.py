"""Human PINX1 (Q96BK5) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 885, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

No unique RNA match. Supply the message explicitly for this scenario.
Assume a mean wait of 328/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "PINX1", active, baseline=0 * U / 1_000_000, existing=True,
    completion=(400 / 328) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start
