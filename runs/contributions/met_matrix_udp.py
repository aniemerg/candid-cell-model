"""Common matrix UDP for SLC25A36 exchange and NME6 phosphotransfer.

RHEA:73583 and 25098, PMIDs 25320081 and 37770567. Only ribose UDP
enters this stock. No initial uridylate load is assumed. The shared
2/T access limit is borrowed from the CTP supply convention.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


udp = cell.stock(matrix, "udp", U)
parts: tuple[Component, ...] = (
    Access(pool=udp, ceiling=2 / T).named("met_matrix_udp_access"),
)
start: dict[Stock, Quantity] = {udp: 0 * U}
