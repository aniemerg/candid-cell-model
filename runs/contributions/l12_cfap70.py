"""PMID 33988244. Algal C2a proteomics associates FAP65 and FAP147
with FAP70. Also see doi:10.1007/s00018-025-05583-2 for mammalian
CFAP65. Transfer this dependence to the human motile cilium as an
effective assembly step. Do not assign an additional outer-arm role.

Vary free CFAP70 at matched ciliary CFAP65 and MYCBPAP input with
no preformed sets. Follow SPAG16 occupancy and KIF9 positioning.
Count one equivalent each across free projection and every C2a-bearing
state plus the respective loose supply. Copy numbers remain open.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_c2a import cilium, projection
from runs.nuclear_inventory import cell


class C2aSupply(Component):
    source = (
        "Assume simultaneous availability of three local subunit sets "
        "and buffered accessory factors. Borrow 1 T encounter at unit "
        "inputs from central contacts. Keep completed sets intact during "
        "subsequent reversible recruitment. No inferred binding order."
    )
    anchor: Stock = reads_amount(U)
    f65: Stock = reads_amount(U)
    f70: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    complete = cycle(rate=assembly * anchor * f65 * f70,
                     per_cycle=[move(1, anchor, ready), spend(1, f65), spend(1, f70)],
                     publish_extent=True)


anchor, f65, f70 = stocks = tuple(
    cell.stock(cilium, name, U) for name in
    ("free_mycbpap_sets", "free_cfap65_sets", "free_cfap70_sets")
)
parts: tuple[Component, ...] = (
    C2aSupply(anchor=anchor, f65=f65, f70=f70, ready=projection),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
