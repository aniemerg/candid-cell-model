"""Human-GEM MAR04670, RHEA:27681. CMPK1 supplies dCDP.
Transfer one phosphate from ATP, increasing dCTP available to
DCTPP1 and the DCTD activation site. Reverse flux spends dCTP to
recharge ATP. Each direction preserves ATP + ADP and dCTP + dCDP.
Use the same mobile NDPK as the dTTP route, retaining its existing
pit recruitment, expression and loss.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_dctd import dctp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn


class CytidylateTransfer(NdpKinaseReturn):
    source = (
        "MAR04670. Assume dilute Mg-loaded NME activity with the same "
        "1/(U² T) coefficient as dTTP donation in l10_ndpk_dt. Assume "
        "unit equilibrium quotient and independent dilute substrate pairs."
    )


charge = CytidylateTransfer(mobile=kinase, donor=atp_c, spent=adp_c,
                            acceptor=dcdp, product=dctp).named("ndpk_charge_dcdp")
restore = CytidylateTransfer(mobile=kinase, donor=dctp, spent=dcdp,
                             acceptor=adp_c, product=atp_c).named("ndpk_return_dctp")
parts: tuple[Component, ...] = (charge, restore)
start: dict[Stock, Quantity] = {}
