"""MAR07886 RHEA:27685. Select matrix NME6:RCC1L O75414.
PMIDs 37439264 and 37770567 support mitochondrial pyrimidine
nucleotide kinase activity. dTDP specificity follows Human-GEM.
Keep IMS-facing NME4 and its cytosolic nucleotide pools separate.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_ctp_return import MatrixCTPReturn
from runs.contributions.l03_dudp import MatrixDeoxyuridineTransfer
from runs.contributions.l03_nme6 import active, atp_m, adp_m
from runs.contributions.l08_pync1 import local
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ThymidineReturn(MatrixCTPReturn):
    source = "Borrow matrix CTP return rate 1/(U² T) under dilute mixed nucleotide occupancy."


class ThymidineRecovery(MatrixDeoxyuridineTransfer):
    source = "Borrow the dUDP dilute rate 1/(U² T), assuming a neutral equilibrium ratio."


dtdp = cell.stock(matrix, "dtdp", U)
parts: tuple[Component, ...] = (
    ThymidineReturn(enzyme=active, ctp=local, cdp=dtdp, adp=adp_m, atp=atp_m),
    ThymidineRecovery(enzyme=active, acceptor=dtdp, product=local, atp=atp_m, adp=adp_m),
    Access(pool=local).named("matrix_dttp_access"),
)
# Each net dTTP consumed returns one ATP while reducing dTTP
# available for SLC25A33 counterexchange against cytosolic CTP or UTP.
start: dict[Stock, Quantity] = {dtdp: 0 * U}
