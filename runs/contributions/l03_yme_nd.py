"""R-HSA-9839146 (PMID 22262461). Choose new MT-ND2 and
MT-ND5 before their respective partner reservations. Assume
exposure on the IMS face only in the orphan interval and borrow
CO2 capture and release rates. Loss of a chain does not remove
its partners, which have not yet been committed.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_mtnd2 import protein as nd2
from runs.contributions.l03_mtnd5 import protein as nd5
from runs.contributions.l03_yme1l1 import IMSProcessing, active, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


def exposed(name, chain):
    held = cell.stock(matrix, f"yme1l1_bound_{name}", U)
    retired = cell.stock(matrix, f"yme1l1_retired_{name}", U)
    processing = IMSProcessing(protease=active, chain=chain, bound=held, retired=retired,
                               atp=atp_c, adp=adp_c, pi=phosphate_c)
    return (
        processing.named(f"yme1l1_{name}_capture"),
        Access(pool=chain).named(f"free_{name}_access"),
        Access(pool=held).named(f"yme1l1_held_{name}_access"),
    ), {held: 0 * U, retired: 0 * U}


proximal, first = exposed("mt_nd2", nd2)
distal, second = exposed("mt_nd5", nd5)
# Limited ND4L leaves more ND2 exposed. Count held chains against
# free YME1L1 and against translation before attributing a deficit
# to retirement. Both protease exits free a site for complex IV.
parts: tuple[Component, ...] = (*proximal, *distal)
start: dict[Stock, Quantity] = {**first, **second}
