"""Reactome R-HSA-9773218 extrapolates mouse neural crest CDH19
association (Huang et al., PMID 34425092) to human plasma membrane.
Use the CDH11 topology as a hypothesis. Retain one p120, one of
CTNNB1 and JUP, and one CTNNA1 per complete tail. The order and
alternative occupancy are assumptions. Borrow shared COPII export
and 1-step surface delivery, lumping maturation into transit without
assigning an unknown protease. Use the cytosolic face convention.

Compare CDH11 alpha docking and CTNNA1 dimerization at equal total
catenin with different SOX10-driven CDH19 supply. Sum one CDH19
across transit and tail states, one p120 from anchored onward, one
distal partner per site including alpha-bound forms. Assume stable
surface chains on the binding timescale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_p120 import p120
from runs.contributions.l05_cdh11_alpha import CdhElevenDock, single
from runs.contributions.l05_cdh11_core import TailCapture, beta, gamma
from runs.contributions.l07_cdh19 import product
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cdh19Dock(CdhElevenDock):
    source = "Assume CDH11-like CTNNA1 binding at 0.3/(U T) and release at 0.3/T for either core."


loaded, outbound, golgi, surface, anchored, b, g, ba, ga = states = tuple(
    cell.stock(cytosol, "cdh19_" + name, U) for name in (
        "copii", "outbound", "golgi", "surface", "surface_p120",
        "p120_ctnnb1", "p120_jup", "p120_ctnnb1_ctnna1", "p120_jup_ctnna1",
    )
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=product, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("export_cdh19"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("cdh19_delivery"),
    TailCapture(tail=surface, adaptor=p120, occupied=anchored, off=0.25 / T).named("cdh19_p120"),
    TailCapture(tail=anchored, adaptor=beta, occupied=b).named("cdh19_beta"),
    TailCapture(tail=anchored, adaptor=gamma, occupied=g).named("cdh19_gamma"),
    Cdh19Dock(site=b, alpha=single, occupied=ba).named("cdh19_beta_alpha"),
    Cdh19Dock(site=g, alpha=single, occupied=ga).named("cdh19_gamma_alpha"),
    Access(pool=anchored).named("cdh19_p120_access"),
    Access(pool=b).named("cdh19_beta_access"),
    Access(pool=g).named("cdh19_gamma_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
