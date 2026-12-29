"""MAR08469. Reuse CMPK1 alongside its existing ATP-CMP and
dATP-UMP reactions. At fixed CDP compare dATP feedback on RRM1
with more dADP available for reverse transfer. Each event preserves
one cytidylate, one deoxyadenylate and all phosphate groups.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l10_cmpk1 import RiboPyrimidineTransfer, cmpk1, datp, dadp
from runs.contributions.l11_nt5c3a import cytosolic_cmp, cdp


class CytidylateExchange(RiboPyrimidineTransfer):
    source = (
        "Cancer Res 62 (2002) 1624 Table 2 recombinant human CMPK1 "
        "donor specificity. Borrow 1/(U² T) from UMP in both directions "
        "for dilute nucleotides and buffered Mg. No conversion of total "
        "hepatocyte copies to additional active sites."
    )


parts: tuple[Component, ...] = (
    CytidylateExchange(sites=cmpk1, mono=cytosolic_cmp, di=cdp, high=datp,
                       low=dadp).named("cmpk1_cmp_datp"),
)
start: dict[Stock, Quantity] = {}
