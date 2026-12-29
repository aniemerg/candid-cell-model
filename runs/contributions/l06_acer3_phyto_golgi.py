"""Human-GEM 2.2.0 MAR20076 (CC BY 4.0), RHEA:45381.
Compare timing of SGPL1 head-group release and ACSL4 demand
at fixed DEGS2 and varying CERT. Count the 20:4 chain across
both phytoceramide pools and one release per ACER3 cleavage.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_golgi as golgi, l06_acer3_phyto as origin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhytoDelivery(golgi.DihydroDelivery):
    source = (
        "PMID 15596449 C16 phytoceramide and C20 ceramide transfer. "
        "Conditionally apply the l12_osbp dilute 5 T basal transit "
        "at unit CERT to 20:4 phytoceramide. Exact rate unknown."
    )


class PhytoRelease(origin.Phytoceramidase):
    source = (
        "MAR20076. Use same low occupancy ACER3 activity as in ER. "
        "Assume rapid product exchange with cytosol-facing enzymes."
    )


phyto = cell.stock(cytosol, "golgi_phytoceramide_c20_4", U)
parts: tuple[Component, ...] = (
    PhytoDelivery(arf=golgi.route.active, scaffold=golgi.route.contact, carrier=golgi.route.cert,
                  er=origin.phyto, golgi=phyto),
    PhytoRelease(enzyme=golgi.active, substrate=phyto, sphingoid=origin.base, acyl=origin.er.acid),
    Access(pool=origin.phyto).named("er_phyto_c20_4_access"),
)
start: dict[Stock, Quantity] = {phyto: 0 * U}
