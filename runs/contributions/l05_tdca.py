"""MAR01837. Follow hepatic amidation per Q14032 and PMID 12810727.
The reversible annotation alone does not establish net thioester
formation from an amide and CoA in human liver. Reuse BAAT turnover.
Compare glycodeoxycholate output with TDCA delivery to BSEP at
limiting deoxycholoyl-CoA. Each occupied site retains one C24,
one taurine and one carrier until CoA return and product release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_dca_ligase import ester, ba
from runs.contributions.l06_returning_tca import ReturningTaurineCapture, local
from runs.contributions.l08_oatp1b1 import tdca
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class ReturningDeoxycholate(ReturningTaurineCapture):
    source = (
        "Assume rapid delivery of activated DCA to peroxisomal BAAT "
        "and return of CoA and TDCA to cytosol as in the glycine arm. "
        "Borrow 1 U midpoints and 1/T processing from cholate."
    )


held = cell.stock(ba.peroxisome, "baat_returning_dca_taurine", U)
parts: tuple[Component, ...] = (
    ReturningDeoxycholate(enzyme=ba.active, donor=ester, taurine=local, complexed=held,
                          free=ba.free_coa, product=tdca),
    Access(pool=ester).named("returning_deoxycholoyl_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
