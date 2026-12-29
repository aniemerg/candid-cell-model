"""OPM-Q96RR4-P54646. Reuse the optional alpha2-beta1-gamma3
cohort in l10_alpha2. Compare GYS1 inhibition after a calcium
transient at matched AMP and ATP. Count one intact trimer on
either side of Thr172 phosphorylation and one ATP converted to
ADP per recovery. Calcium is a signal under rapid CaM exchange.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_adipor1 import CalciumAMPKRecovery, calcium, camkk2
from runs.contributions.l10_alpha2 import active, inactive, atp_c, adp_c


class AlphaTwoRecovery(CalciumAMPKRecovery):
    source = (
        "PMID 16054096 mammalian CaMKKbeta-dependent AMPK activation. "
        "P54646 Thr172 is on the catalytic subunit. Assume direct "
        "access in the assembled CPX-5843 cohort, whose specific "
        "kinetics remain unknown. Borrow alpha1 1 U calcium midpoint, "
        "1/(U² T) dilute rate and 2/T substrate ceiling. Retain "
        "l10_alpha2 phosphatase sensitivity and trimer turnover."
    )


parts: tuple[Component, ...] = (
    AlphaTwoRecovery(kinase=camkk2, signal=calcium, target=inactive, product=active,
                     atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
