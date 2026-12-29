"""Supply incomplete cytosolic RS1 and RS2 instead of complete
l01_armc2 cargoes. Compare ARMC2 usage and repeat completion when
one precursor is in excess. Each completion retains one NME5
complement through transit. Each combined RS1/2/3 set contains two.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_armc2 import cargo, second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpokeNeckAssembly(Component):
    source = (
        "P56597, R-HSA-9995400 supports NME5 in RS1 and RS2 necks. "
        "PDB 8WZB resolves mouse head-neck monomer with Nme5. Use "
        "one complete NME5 allotment per spoke without assigning "
        "human copy number. Assume completion before transport in this "
        "cohort, other subunits supplied, equal 1 T encounters at unit "
        "inputs as in l01_armc2 and no dissociation during delivery."
    )
    available: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=limit * available, grant=proportional)
    attach = parameter(1 / (U * T), nonnegative=True)
    finish_one = cycle(rate=attach * available * first,
                       per_cycle=[move(1, first, one), spend(1, available)], publish_extent=True)
    finish_two = cycle(rate=attach * available * second,
                       per_cycle=[move(1, second, two), spend(1, available)], publish_extent=True)


available = cell.stock(cytosol, "available_nme5_spoke_sets", U)
first = cell.stock(cytosol, "rs1_without_nme5", U)
other = cell.stock(cytosol, "rs2_without_nme5", U)
parts: tuple[Component, ...] = (
    SpokeNeckAssembly(available=available, first=first, second=other, one=cargo, two=second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (available, first, other)}
