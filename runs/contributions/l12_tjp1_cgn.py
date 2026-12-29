"""Replace direct junctional CGN input with mobile cingulin in an
epithelial pulse. Vary available ZO-1 junction sites and compare
GEF-H1-dependent exchange and DIAPH1 growth. Count CGN across
mobile, positioned and GEF-H1-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cgn import site
from runs.contributions.l02_tjp1 import docked, linked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CingulinPosition(Component):
    source = (
        "PMID 35259394, ZO-1 ZU5-dependent CGN recruitment at "
        "epithelial junctions. Assume ZO-1 excess and accessible "
        "ZU5 with or without actin. Ignore reciprocal stabilization "
        "in this dilute CGN limit. Borrow ZO-1 docking 1/(U T) "
        "and 2 T residence. Release after GEF-H1 departure only."
    )
    mobile: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    arrive = flow(source=mobile, target=junction,
                  rate=capture * mobile * (docked + linked), publish_total=True)
    depart = flow(source=junction, target=mobile, rate=off * junction)


mobile = cell.stock(cytosol, "mobile_cingulin", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("junction_cgn_access"),
    CingulinPosition(mobile=mobile, junction=site, docked=docked, linked=linked),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
