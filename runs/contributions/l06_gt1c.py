"""At fixed ST8SIA5 output compare GT2 retention and GD1b delivery
as Golgi UDP-galactose changes. Each GT1c consumes one GT3 backbone,
one GalNAc and one galactose, retaining three sialates and releasing
two UDP. Do not assign GT1b surface binding to the positional isomer.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_gd1b import GanglioExtension, b4galnt1, b3galt4, galnac, gal, udp, golgi_stock
from runs.contributions.l11_st8sia5 import gt3


class CSeriesTransfer(GanglioExtension):
    source = (
        "Human-GEM MAR00857 O96024. PMC7079781 vertebrate c-series "
        "extension by B4GALNT1 then B3GALT4. Use Golgi donors with "
        "b-series dilute coefficients 0.25 and 1/(U² T) assuming "
        "low combined lipid occupancy. Buffer protons and metals."
    )


gt2 = golgi_stock("gt2")
gt1c = golgi_stock("gt1c")
parts: tuple[Component, ...] = (
    CSeriesTransfer(active=b4galnt1, site=gt3, donor=galnac, product=gt2,
                    released=udp, activity=0.25/(U*U*T)).named("b4galnt1_gt2"),
    CSeriesTransfer(active=b3galt4, site=gt2, donor=gal, product=gt1c,
                    released=udp).named("b3galt4_gt1c"),
)
start: dict[Stock, Quantity] = {gt2: 0 * U, gt1c: 0 * U}
