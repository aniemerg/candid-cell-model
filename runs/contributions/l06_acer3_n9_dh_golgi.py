"""Human-GEM 2.2.0 MAR20080 (CC BY 4.0), RHEA:45361.
At matched CERS4 compare SPHK2 substrate recovery against ER
DEGS2 conversion as CERT changes. Assume dilute transit and
Golgi hydrolysis as for C20:4 dihydroceramide (PMID 15596449
supports the class). Count a single released 11Z C20 and
sphinganine pair per cleavage. ER allocation is in l06_acer3_n9_dh.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_golgi as g, l06_acer3_n9_dh as source
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


lipid = cell.stock(cytosol, "golgi_dihydroceramide_c20_1", U)
parts: tuple[Component, ...] = (
    g.DihydroDelivery(arf=g.route.active, scaffold=g.route.contact, carrier=g.route.cert,
                      er=source.dihydro, golgi=lipid).named("golgi_c20_1_dh_delivery"),
    g.GolgiCleavage(enzyme=g.active, substrate=lipid, sphingoid=g.sphinganine,
                    acyl=source.n9.acid).named("golgi_c20_1_dh_release"),
)
start: dict[Stock, Quantity] = {lipid: 0 * U}
