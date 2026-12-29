"""Q702N8. PMID 15454575 supports Xin repeat-mediated filament
protection. PMID 17925400 reports mouse Xin-alpha association with
beta-catenin and enhanced actin bundling. Transfer to an accessible
cardiac ACTC1 subset at the intercalated disc before decoration.
Use mobile CTNNB1 with epithelial-specific inputs off.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_actc1 import mature
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_xirp2 import XinCoverage
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XinAssociation(TransContact):
    source = "Assume 1:1 CTNNB1 engagement at 1/(U T) with 2 T dwell before actin capture."


class EnhancedCoverage(XinCoverage):
    source = (
        "Borrow two-contact footprint, 2 and 4 T residence from "
        "XIRP2. Assume doubled capture with CTNNB1 and release of "
        "both ACTC1 contacts before CTNNB1 departure."
    )


free, linked, one, two, linked_one, linked_two = states = tuple(cell.stock(cytosol, key, U) for key in (
    "mobile_xirp1", "xirp1_ctnnb1", "xirp1_actc1", "xirp1_actc1_pair",
    "xirp1_ctnnb1_actc1", "xirp1_ctnnb1_actc1_pair",
))

parts: tuple[Component, ...] = (
    XinAssociation(receptor=free, sites=beta, occupied=linked),
    Access(pool=free).named("xirp1_free_access"),
    Access(pool=linked).named("xirp1_linked_access"),
    # Loosening here and filamin C capture (l01b_xirp1_flnc) both draw on doubly attached Xin.
    Access(pool=two).named("xirp1_actc1_pair_access"),
    XinCoverage(mobile=free, polymer=mature, single=one, reinforced=two).named("xirp1_basal"),
    EnhancedCoverage(mobile=linked, polymer=mature, single=linked_one, reinforced=linked_two,
                     capture=2 / (U * T)),
)
# Compare CFL2 release across CTNNB1 inputs. Each occupied state
# holds one or two ACTC1 with ADP. Count all linked forms in CTNNB1.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
