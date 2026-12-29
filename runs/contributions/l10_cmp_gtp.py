"""MAR08464 RHEA:79858. At fixed cytidylate supply compare GTP
available to guanylyl cyclase as CDP accumulates or CMP returns
from the Golgi. Each transfer conserves one guanylate, one cytidylate
and their total phosphate count. Count the nuclear-accessible share
within existing mobile pools in the rapid pore exchange limit.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l10_cmpk1 import RiboPyrimidineTransfer, cmpk1
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_nt5c3a import cytosolic_cmp, cdp


class GuanylateTransfer(RiboPyrimidineTransfer):
    source = (
        "P30085. Cancer Res 62 (2002) 1624 recombinant human UMP/CMP "
        "kinase donor comparison supports GTP use. Borrow ATP dilute "
        "coefficient 1/(U² T) in each direction, Mg buffered. Treat "
        "the active stock as nucleocytosolic equivalents. Assume fast "
        "access to nuclear enzyme without adding a second copy of the "
        "shared kinase or converting hepatocyte copy count into sites."
    )


parts: tuple[Component, ...] = (
    GuanylateTransfer(sites=cmpk1, mono=cytosolic_cmp, di=cdp, high=gtp, low=gdp).named("cmp_gtp_guanylatetransfer"),
)
start: dict[Stock, Quantity] = {}
