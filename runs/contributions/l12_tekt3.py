"""Q9BXF9. PMC10917850 Fig 4 and doi:10.1038/s41467-026-69714-4
support mammalian flagellar tektin bundles and TEKT3-dependent
TEKTIP1 binding. Transfer a local co-occupancy hypothesis from
mouse flagella only. Exclude human respiratory and oviductal cilia
where the additional TEKT3 arrangement is absent. Do not infer the
number of full filaments from this contact equivalent.

At matched TEKT1-bearing ribbons compare TEKT1 return and TEKTIP1
availability with varying TEKT3. Count each new form once toward
the occupied TEKT1, TEKT2, TEKT4 and TEKT3 cohorts. Only protected
also retains TEKTIP1. Existing bare-pair capture continues separately.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_tektip1 import BundleRetention, three, factor
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tekt1 import bundle
from runs.nuclear_inventory import cell


class RibbonExtension(BundleRetention):
    source = (
        "Assume the same 1 T unit-input captures and 10 T residences "
        "as the bare-pair route. Require TEKT3 departure before TEKT1 "
        "release, allowing 2/T competition at each shared pool."
    )


exposed = cell.stock(cilium, "ribbon_tekt1_tekt2_tekt4_tekt3", U)
protected = cell.stock(cilium, "ribbon_tekt1_tekt2_tekt4_tekt3_tektip1", U)
parts: tuple[Component, ...] = (
    Access(pool=three).named("ribbon_tekt3_access"),
    Access(pool=factor).named("ribbon_tektip1_access"),
    RibbonExtension(pair=bundle, three=three, factor=factor, exposed=exposed, protected=protected),
)
start: dict[Stock, Quantity] = {exposed: 0 * U, protected: 0 * U}
