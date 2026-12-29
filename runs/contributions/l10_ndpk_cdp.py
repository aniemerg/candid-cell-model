"""MAR04028 RHEA:25240. CDP from DOLK and CMPK1 can regain
a phosphate from ATP or PEP. Compare PKM competition and available
CTP for phospholipid synthesis. At excess CTP, the reverse transfer
can restore ATP. Preserve ATP + ADP and CDP + CTP across both events.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_glycan import kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn
from runs.contributions.l10_srd5a3 import cdp, ctp


class CytidineExchange(NdpKinaseReturn):
    source = (
        "P15531. Apply the l10_ndpk_dc low occupancy approximation "
        "to ribonucleotides at 1/(U² T) either way, assuming unit "
        "equilibrium quotient. Only the existing mobile sites act."
    )


parts: tuple[Component, ...] = (
    CytidineExchange(mobile=kinase, donor=atp_c, spent=adp_c, acceptor=cdp,
                     product=ctp).named("ndpk_charge_cdp"),
    CytidineExchange(mobile=kinase, donor=ctp, spent=cdp, acceptor=adp_c,
                     product=atp_c).named("ndpk_return_ctp"),
    Access(pool=cdp).named("cytosolic_cdp_access"),
)
start: dict[Stock, Quantity] = {}
