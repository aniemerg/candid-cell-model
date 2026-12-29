"""PMID 15199155 reports SENP1 deconjugation of HDAC1 in AR
transcription studies. Extrapolate substrate recognition alone to the
optional epithelial HDAC1 pulse. Treat commitment in l07_hdac1_sumo
as reversible until proteolysis. At matched SUMO1-HDAC1 input compare
available reader versus retired equivalents across SENP1 amounts.
Both exits return one SUMO1, only hydrolysis alone recovers intact HDAC1.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_hdac1_sumo as target
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l10_senp import senp1


class HDACRecovery(Sin3aReset):
    source = "Borrow SIN3A deconjugation 1/(U T) with buffered water. Retain SENP1."


parts: tuple[Component, ...] = (
    target.RemodelerAccess(pool=target.committed).named("sumo1_hdac1_access"),
    HDACRecovery(protease=senp1, tagged=target.committed, plain=target.hdac, sumo=target.released),
)
start: dict[Stock, Quantity] = {}
