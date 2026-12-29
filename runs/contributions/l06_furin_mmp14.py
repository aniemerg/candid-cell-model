"""R-HSA-1602466. Select MMP14 and FURIN. At matched ER cargo
and pro-cadherin input vary free Golgi FURIN and compare surface
MMP14 dimer formation and collagen access. Include loaded cargo
in the coat total and held cargo in FURIN totals. Count one prodomain
per mature chain through delivery, pairing and surface loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l11_copii import Budding, free
from runs.contributions import l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiMaturation(MatrixProcessing):
    source = (
        "PMID 8804434 MMP14 activation by FURIN. Assume eligible "
        "proenzyme arrives via common COPII, one productive encounter "
        "per chain at unit input over 1 T, then a 2 T processing "
        "delay as for inhibin B. Buffer water and metals. Omit bypass "
        "processing and delivery of uncleaved chains."
    )


class SurfaceSorting(ex.Exocyst):
    source = (
        "R-HSA-1605825. Select MMP14. PMID 20605060 discusses "
        "vesicular surface delivery. Assume a generic exocyst route "
        "for processed cargo, with one chain per effective carrier "
        "and no polarized targeting. Borrow shared exocyst capture "
        "1/(U T) and SNARE pairing 2/(U T). Count one exocyst and "
        "one MMP14 per tether. Compare surface pairing across SNARE "
        "availability. Treat Golgi exit into mobile carriers as rapid."
    )


er, loaded, outbound, golgi, held, mature, peptide, tether = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_pro_mmp14", "copii_pro_mmp14", "outbound_pro_mmp14", "golgi_pro_mmp14",
        "golgi_furin_pro_mmp14", "golgi_mature_mmp14", "golgi_mmp14_prodomain", "exocyst_mmp14_carrier",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("mmp14_export"),
    GolgiMaturation(enzyme=furin, precursor=golgi, held=held, mature=mature, peptide=peptide,
                    turnover=0.5 / T),
    SurfaceSorting(mobile=mature, free=ex.free, bound=tether, membrane=monomer,
                   ready=ex.ready, cis=ex.cis).named("mmp14_surface_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
