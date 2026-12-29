"""Q9Y5S2, PMID 21457715, lamellar actomyosin context. PMC4182185
supports MYPT1 Thr696 as an MRCK assay readout. Select the cortical
PP1-bound fraction as accessible. Compare MPRIP capture and persistence
of phosphorylated light chain at fixed CDC42. Each inhibitory mark
holds one phosphate until common l12_rock2 recovery, without altering
light-chain phosphate directly.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_mypt1 import active as phosphatase
from runs.contributions.l12_mrckb import CorticalKinase, active, gtp, atp_c, adp_c
from runs.contributions.l12_rock2 import inhibited


class MrckPhosphataseMark(CorticalKinase):
    source = (
        "Use the same MRCK beta supply and 1 U CDC42 half-localization "
        "as direct light-chain marking. Assume equal unsaturated transfer "
        "at 2/(U² T) before localization, with negligible enzyme occupancy."
    )


parts: tuple[Component, ...] = (
    MrckPhosphataseMark(enzyme=active, signal=gtp, plain=phosphatase,
                        marked=inhibited, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
