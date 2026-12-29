"""MAR07890 RHEA:27681. Human CMPK2 accepts dCMP with ATP
(PMID 17999954). Select NME6:RCC1L for matrix dCDP/dCTP exchange
with the same O75414 substrate assumption as l03_dtdp. Reuse
existing dCTP transport and polymerase input.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_dudp import MatrixDeoxyuridineTransfer
from runs.contributions.l03_ctp_return import MatrixCTPReturn
from runs.contributions.l03_nme6 import active, kinase, atp_m, adp_m
from runs.contributions.l03_polg2 import dctp
from runs.contributions.l05_tk2 import dcmp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DeoxycytidinePhosphorylation(MatrixDeoxyuridineTransfer):
    source = (
        "Assume 1/(U² T) for dilute dCMP phosphorylation, tenfold "
        "the weak CMP coefficient and equal to the NME6 dUDP proxy. "
        "Ignore reverse CMPK2 in the ATP-rich salvage regime."
    )


class DeoxycytidineRecovery(MatrixDeoxyuridineTransfer):
    source = "Borrow NME6 dilute dUDP coefficient 1/(U² T). Buffer Mg."


class DeoxycytidineReturn(MatrixCTPReturn):
    source = "Borrow CTP return rate 1/(U² T) to preserve reversible exchange at unit ratio."


dcdp = cell.stock(matrix, "dcdp", U)
parts: tuple[Component, ...] = (
    DeoxycytidinePhosphorylation(enzyme=kinase, acceptor=dcmp, product=dcdp, atp=atp_m, adp=adp_m),
    DeoxycytidineRecovery(enzyme=active, acceptor=dcdp, product=dctp, atp=atp_m, adp=adp_m).named("dcdp_deoxycytidinerecovery"),
    DeoxycytidineReturn(enzyme=active, ctp=dctp, cdp=dcdp, adp=adp_m, atp=atp_m),
)
# Two ATP to ADP after TK2 per net dCMP reaching dCTP. A high ADP
# pulse can instead withdraw dCTP from POLG and SLC25A33/36.
start: dict[Stock, Quantity] = {dcdp: 0 * U}
