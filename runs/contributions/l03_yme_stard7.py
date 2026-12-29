"""R-HSA-9839772 PMID 31695197. Select mature IMS STARD7 after
PARL cleavage. Only free carrier moves phosphatidylcholine. Replace
the implicit STARD7 loss with explicit YME1L1 processing. Assume
substrate-free capture with no PC retained on the protease.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_lonp1 import lon_model
from runs.contributions.l03_stard7 import active
from runs.contributions.l03_yme1l1 import active as yme, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TransferProteinCapture(lon_model(0.1 / (U * T))):
    source = (
        "Borrow only the reversible capture and digestion law. Use "
        "IMS-facing YME1L1 and cytosol-equilibrated ATP. With equal "
        "1/T escape and high ATP processing, 0.1/(U T) capture gives "
        "the prior 0.05/T loss at unit protease. One ATP minimum."
    )


held = cell.stock(matrix, "yme1l1_bound_stard7", U)
retired = cell.stock(matrix, "yme1l1_retired_stard7", U)
route = TransferProteinCapture(protease=yme, client=active, held=held, retired=retired,
                               atp=atp_c, adp=adp_c, pi=phosphate_c)
# At fixed PARL release compare free carrier and tafazzin PC input
# with an orphan COX4I1 pulse. Include held in both protein balances.
parts: tuple[Component, ...] = (route, Access(pool=held).named("yme_stard7_access"))
start: dict[Stock, Quantity] = {held: 0 * U, retired: 0 * U}
