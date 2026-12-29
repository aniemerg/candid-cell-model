"""MAR01842 net reaction, MeSH D013658, human BAAT PMID 17256745.
The existing SLC27A5 ligation accounts for ATP to AMP and PPi.
Capture removes one activated lithocholate and local taurine until
amide release. Compare glycine conjugation and SULT2A1 demand on
PAPS with identical lithocholate supply and no external TLCA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_baat as ba
from runs.contributions.l06_returning_tca import ReturningTaurineCapture, local
from runs.contributions.l05_tlca import tlca
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class ReturningLithocholate(ReturningTaurineCapture):
    source = (
        "Assume rapid delivery of activated LCA to peroxisomal BAAT "
        "and return of CoA and TLCA to cytosol as in the glycine arm. "
        "Borrow 1 U midpoints and 1/T processing from cholate."
    )


held = cell.stock(ba.peroxisome, "baat_returning_lca_taurine", U)
parts: tuple[Component, ...] = (
    ReturningLithocholate(enzyme=ba.active, donor=ba.litho, taurine=local, complexed=held,
                          free=ba.free_coa, product=tlca),
    Access(pool=ba.litho).named("returning_lithocholoyl_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
