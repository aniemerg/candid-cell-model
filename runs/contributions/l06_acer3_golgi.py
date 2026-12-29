"""Human-GEM 2.2.0 MAR20074 (CC BY 4.0), Q9NUN7.
At matched ER N-arachidonoylsphinganine input vary CERT.
Compare release to nascent ER base versus SPHK2-accessible
sphinganine. Count one arachidonate per cleavage across both
compartments and one active ACER3 across both locations.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l06_acer3 as er, l12_osbp as route
from runs.contributions.l06_sphk2 import sphinganine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Location(Component):
    source = (
        "PMC2832947 ER and Golgi ACER3. Assume effective basal "
        "reversible redistribution with 10 T ER and 5 T Golgi "
        "residence, shared synthesis and turnover at ER only."
    )
    early: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    forward = parameter(0.1 / T, nonnegative=True)
    reverse = parameter(0.2 / T, nonnegative=True)
    supply = flow(source=early, target=late, rate=forward * early)
    recover = flow(source=late, target=early, rate=reverse * late)


class DihydroDelivery(route.CeramideDelivery):
    source = (
        "PMID 15596449 supports C20 ceramide and C16 dihydroceramide "
        "transfer. Extrapolate to 20:4 dihydroceramide conditionally "
        "with dilute l12_osbp contact dependence."
    )


class GolgiCleavage(er.UnsaturatedCeramidase):
    source = (
        "MAR20074. Assume unit ER coefficient and rapid exchange of "
        "Golgi products with general cytosol-accessible lipid pools."
    )


active = cell.stock(cytosol, "golgi_active_acer3", U)
lipid = cell.stock(cytosol, "golgi_dihydroceramide_c20_4", U)
parts: tuple[Component, ...] = (
    Location(early=er.active, late=active),
    DihydroDelivery(arf=route.active, scaffold=route.contact, carrier=route.cert, er=er.lipid, golgi=lipid),
    GolgiCleavage(enzyme=active, substrate=lipid, sphingoid=sphinganine, acyl=er.acid),
    Access(pool=er.lipid).named("er_dihydroceramide_c20_4_access"),
    Access(pool=er.active).named("er_acer3_access"),
)
start: dict[Stock, Quantity] = {active: 0 * U, lipid: 0 * U}
