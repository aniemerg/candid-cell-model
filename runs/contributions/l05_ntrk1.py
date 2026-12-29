"""P04629 RHEA:10596. Reactome R-HSA-167674 supports PLCG1
docking at phospho-Y785 on active TrkA. Assume that site accessible
on each supplied NGF-activated pair alongside GAB1 signaling. Borrow
TrkB rapid docking (0.5 U midpoint) and a single effective PLCG1
mark at 1/T with unit ATP and saturating PLCG1. Vary GAB1 with the
same receptor pulse. Activated PLCG1 and GAB1-associated PI3K now
draw on the same PIP2. Keep existing TrkA supply and retirement.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ntrk2 import TrkBTransfer, free, product, atp_c, adp_c
from runs.contributions.l09_pik3r1 import receptor


class TrkATransfer(TrkBTransfer):
    source = __doc__


parts: tuple[Component, ...] = (
    TrkATransfer(receptor=receptor, plc=free, marked=product, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
