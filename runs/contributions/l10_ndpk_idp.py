"""MAR04291 RHEA:30350. IDP hydrolysis supplies IMP plus Pi.
Phosphorylation first spends ATP and lets ITPA return IMP plus PPi.
In the reverse direction ITP can donate a phosphate to ADP before
NUDT16 cleavage. Compare Pi and PPi at equal IMP recovery. Keep
external ITP and IDP separate.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_glycan import kinase
from runs.contributions.l04_nudt16 import idp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_itpa import itp
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn


class InosinePhosphateTransfer(NdpKinaseReturn):
    source = (
        "Human-GEM NME1 assignment. Assume the l10_ndpk_cdp "
        "1/(U² T) dilute coefficients both ways. Treat U as the "
        "same amount for IDP and ITP. Local hydrolase Km mappings "
        "are independent illustrative activity scales."
    )


parts: tuple[Component, ...] = (
    InosinePhosphateTransfer(mobile=kinase, donor=atp_c, spent=adp_c, acceptor=idp,
                            product=itp).named("ndpk_charge_idp"),
    InosinePhosphateTransfer(mobile=kinase, donor=itp, spent=idp, acceptor=adp_c,
                            product=atp_c).named("ndpk_return_itp"),
    Access(pool=idp).named("cytosolic_idp_access"),
    Access(pool=itp).named("cytosolic_itp_access"),
)
start: dict[Stock, Quantity] = {}
