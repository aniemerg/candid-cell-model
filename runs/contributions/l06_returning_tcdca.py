"""Human-GEM 2.2.0 MAR01723 (CC BY 4.0), RHEA:49785.
At fixed cytosolic CDCA activation compare glycine conjugation
and BSEP delivery as local taurine varies. Count one BAAT site,
one taurine and one activated C24 in the complex. Return one
cytosolic CoA on transfer, before the existing TCDCA export.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca_ligase import ester, ba
from runs.contributions.l05_tcdca import bile
from runs.contributions.l06_returning_tca import ReturningTaurineCapture, local
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class ReturningChenodeoxycholate(ReturningTaurineCapture):
    source = (
        "Q14032, PMID 12810727. Borrow returning cholate 1 U "
        "half scales and 1/T processing for the ER-derived ester "
        "at rapid peroxisomal access. Do not infer equal affinity "
        "or convert total hepatocyte BAAT lifetimes to T."
    )


held = cell.stock(ba.peroxisome, "baat_returning_cdca_taurine", U)
parts: tuple[Component, ...] = (
    ReturningChenodeoxycholate(enzyme=ba.active, donor=ester, taurine=local, complexed=held,
                               free=ba.free_coa, product=bile),
    Access(pool=ester).named("returning_chenodeoxycholoyl_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
