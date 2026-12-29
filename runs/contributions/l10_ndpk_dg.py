"""MAR04570 RHEA:27693. GUK1 supplies cytosolic dGDP. Compete
with PKLR for charging, exchanging ATP demand against PEP demand.
At high ADP the reverse route removes the dGTP signal driving RNR
back to ADP selectivity. Each net exchange conserves both adenylate
and deoxyguanylate totals. Leave mitochondrial pools separate.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_glycan import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn
from runs.contributions.l10_pyruvate import dgdp, dgtp


class DeoxyguanylateTransfer(NdpKinaseReturn):
    source = (
        "P15531 NME1. Assume equal deoxynucleotide specificity in "
        "the dilute regime and borrow 1/(U² T) in both directions "
        "from l10_ndpk_dc. Use dGDP allocation in l10_dck."
    )


parts: tuple[Component, ...] = (
    DeoxyguanylateTransfer(mobile=kinase, donor=atp_c, spent=adp_c, acceptor=dgdp,
                           product=dgtp).named("ndpk_charge_dgdp"),
    DeoxyguanylateTransfer(mobile=kinase, donor=dgtp, spent=dgdp, acceptor=adp_c,
                           product=atp_c).named("ndpk_return_dgtp"),
)
start: dict[Stock, Quantity] = {}
