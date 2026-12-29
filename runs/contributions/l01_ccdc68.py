"""PMID 28422092 Fig 6a, human U2OS localization. Use ODF2 as
an indirect appendage cue given weak physical association. Compare
CEP170 available to CCDC120 and anchored polymer at matched ODF2
with different mobile CCDC68 inputs. Count mobile, appendage and
CEP170-bound CCDC68 once each. No extra ODF2 consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc120 import competitor
from runs.contributions.l12_cp110 import odf2, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AppendageLocalization(Component):
    source = (
        "Borrow CCDC120 1 U half-response including MARK4-bound sites, "
        "1 T limiting recruitment and 4 T residence. Require free adaptor "
        "for departure and assume stable CEP170 capture over this pulse."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    on = parameter(1 / T, nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    _sites = empty + bound
    arrive = flow(source=mobile, target=local, rate=on * mobile * _sites / (1 * U + _sites),
                  publish_total=True)
    leave = flow(source=local, target=mobile, rate=off * local)


mobile = cell.stock(cytosol, "mobile_ccdc68", U)
parts: tuple[Component, ...] = (
    AppendageLocalization(mobile=mobile, local=competitor, empty=odf2, bound=occupied),
    Access(pool=competitor).named("appendage_ccdc68_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
