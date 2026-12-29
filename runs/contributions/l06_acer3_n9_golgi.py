"""Human-GEM 2.2.0 MAR20078 (CC BY 4.0), Q9NUN7.
Compare sphingosine recovery at matched CERS4 and varied
Golgi ACER3. One 11Z C20 chain is retained through CERT
delivery until released by either ER or Golgi hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_golgi as golgi, l06_acer3_n9 as er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MonoeneTransfer(golgi.DihydroDelivery):
    source = (
        "PMID 15596449 C20 ceramide transfer. Extrapolate to 11Z "
        "at dilute l12_osbp basal 0.2/(U T) plus ARF1 stimulation."
    )


def transit(tag, substrate, lipid, base, acid):
    return (
        MonoeneTransfer(arf=golgi.route.active, scaffold=golgi.route.contact,
                        carrier=golgi.route.cert, er=substrate, golgi=lipid).named(tag + "_transfer"),
        golgi.GolgiCleavage(enzyme=golgi.active, substrate=lipid,
                            sphingoid=base, acyl=acid).named(tag + "_cleavage"),
        Access(pool=substrate).named(tag + "_er_access"),
    )


ceramide = cell.stock(cytosol, "golgi_ceramide_c20_1", U)
parts: tuple[Component, ...] = transit("cer_c20_1", er.ceramide, ceramide, er.sphingosine, er.acid)
start: dict[Stock, Quantity] = {ceramide: 0 * U}
