"""R-HSA-8944266, PMC2645815. Cartilage alpha3(XI) derives from
COL2A1 with different processing from alpha1(II). Treat the common
ER stock as competent for either fate, lumping subsequent differences
into assembly. One COL11A1, one COL11A2 and one COL2A1 supply one XI.
Use the existing II/XI partner stock instead of a direct matrix pulse.

At equal COL2A1, added COL11A2 can both supply the missing XI partner
and divert chains from type II. Count one COL2A1 per XI versus three
per II. V/XI hybrid assembly also draws two COL11A1 per hybrid and
competes for COL5A2 with canonical V. Ignore processing fragments.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l02_col2a1 import chain, partner
from runs.contributions.l02_col9a1 import ThreeCollagenChains
from runs.contributions.l12_col11 import xi
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CartilageXI(ThreeCollagenChains):
    source = "R-HSA-8944266. Borrow IX assembly scale 1 U/T at unit chain inputs."


class CartilageXIExport(Component):
    source = "Allow two shared chain turnovers/T. Assume 2 T secretion as for type II."
    alpha1: Stock = reads_amount(U)
    alpha3: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    first_access = share(alpha1, capacity=limit * alpha1, grant=proportional)
    third_access = share(alpha3, capacity=limit * alpha3, grant=proportional)
    secrete = flow(source=golgi, target=matrix, rate=transit * golgi, publish_total=True)


a2, folded, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_col11a2", "er_collagen_xi", "collagen_xi_loaded", "collagen_xi_outbound", "golgi_collagen_xi",
    )
)
parts: tuple[Component, ...] = (
    CartilageXI(first=xi, second=a2, third=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xi_export"),
    CartilageXIExport(alpha1=xi, alpha3=chain, golgi=golgi, matrix=partner),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
