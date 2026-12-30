"""Human EXOSC3 (Q9NQT5) competes for NatA, acetyl-CoA and ribosomes.

UniProtKB Q9NQT5 reports N-acetylalanine after initiator removal.
Site evidence, PMID 19413330, 22223895, 22814378. NatA specificity is inferred by class
from human N-terminal proteomics (PMC2688859).
PMID 34639033, Table S1 row 456, human A-431 control.
The reported corrected fraction is 100% for the NatA substrate class.
This observation is a comparison point, independent of the assumed rate.

Human Protein Atlas, ENSG00000107371, hepatocytes 2 nCPM.
Assume a mean wait of 275/400 T from the UniProt length.
Binding holds a ribosome and the enzyme until escape or turnover.
Plain completion competes with transfer. Both products have the same
assumed loss. No effect on later protein function is inferred.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_nata import active
from runs.processing_clients import nascent_acetylation

client = nascent_acetylation(
    "EXOSC3", active, baseline=2 * U / 1_000_000, existing=False,
    completion=(400 / 275) / T, encounter=1 / (U * T), half=0.5 * U,
    off=0.5 / T, turnover=2 / T, loss=0.05 / T,
)
parts = client.parts
start = client.start

parts = (*parts, *shared_draws(client.processed))
