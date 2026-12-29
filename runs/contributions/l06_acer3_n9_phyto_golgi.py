"""Human-GEM 2.2.0 MAR20082 (CC BY 4.0), RHEA:45365.
Compare timing of phytosphingosine recycling at fixed ER ACER3
across CERT inputs. Count one C20 chain across both compartments
until cleavage. Borrow C20:4 phytoceramide transfer and release
rates under the same low combined loading assumption.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_phyto_golgi as ref
from runs.contributions.l06_acer3_n9_dh import branch, n9, phyto
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


lipid = cell.stock(cytosol, "golgi_phytoceramide_c20_1", U)
parts: tuple[Component, ...] = (
    ref.PhytoDelivery(arf=ref.golgi.route.active, scaffold=ref.golgi.route.contact,
                      carrier=ref.golgi.route.cert, er=phyto, golgi=lipid).named("phyto_c20_1_transit"),
    ref.PhytoRelease(enzyme=ref.golgi.active, substrate=lipid, sphingoid=branch.base,
                     acyl=n9.acid).named("golgi_phyto_c20_1_release"),
    Access(pool=phyto).named("er_phyto_c20_1_access"),
)
start: dict[Stock, Quantity] = {lipid: 0 * U}
