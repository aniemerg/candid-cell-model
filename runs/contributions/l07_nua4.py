"""Illustrative redistribution of a finite pool of NuA4 association signals."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.acetylation import yeats4_bound
from runs.nuclear_inventory import cell, nucleus


class NuA4Association(Component):
    """Count reporter equivalents, excluding any extra YEATS4 or H3 sites.

    R03 O95619 supports H3K27ac reading and NuA4 membership separately.
    Enrichment near recruited readers is a hypothesis. The reversible signal
    can lag recruitment and does not imply direct binding or complex assembly.
    Both rates and the initially unlocalized reporter pool are synthetic.
    """

    source = "O95619 GO:0140119 (89878), GO:0035267 (89901, 89902), all IDA."
    reader: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    enrichment = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    associate = flow(source=available, target=local, rate=enrichment * reader * available)
    disperse = flow(source=local, target=available, rate=turnover * local)


nua4_available = cell.stock(nucleus, "nua4_available_signal", U)
nua4_local = cell.stock(nucleus, "nua4_local_signal", U)
start: dict[Stock, Quantity] = {nua4_available: 1 * U, nua4_local: 0 * U}
association = NuA4Association(reader=yeats4_bound, available=nua4_available, local=nua4_local)
parts: tuple[Component, ...] = (association,)
