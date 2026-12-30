"""Human MOB4 (Q9Y3A3) competes for NatA, acetyl-CoA and ribosomes.

PMID 34639033, Table S1 row 761, human A-431 control.
The reported corrected fraction is 15% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000115540, hepatocytes 29.6 nCPM.
Assume a mean wait of 225/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "MOB4", active, baseline=29.6 * U / 1_000_000, existing=True,
    completion=(400 / 225) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start

parts = (*parts, *shared_draws(client.plain, client.processed))
