"""Vary imported TRMT11 at fixed TRMT112 and follow WARS2 substrate
and cytosolic THUMPD3 assembly. Count both matrix subunits in each
added active complex. Hold baseline assembled delivery unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l06_trmt112 import free
from runs.contributions.l06_trmt11 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixTrmtAssembly(Component):
    source = (
        "CPX-2848 one TRMT11 and one TRMT112. PMID 42689413 supports "
        "human mitochondrial import and joint activity. Assume both "
        "arrive separately and assemble in matrix. Draw import-competent "
        "TRMT112 from the existing free pulse. SAM is transient and "
        "consumed by l06_trmt11 at transfer, not again at assembly. "
        "Borrow 1 T unit-input assembly from cytosolic partners, 1 T "
        "import with transit costs implicit. Retain basal complex supply."
    )
    catalytic: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=catalytic, target=imported, rate=transit * catalytic)
    deliver = flow(source=partner, target=cofactor, rate=transit * partner)
    assemble = cycle(rate=binding * imported * cofactor,
                     per_cycle=[move(1, imported, complete), spend(1, cofactor)], publish_extent=True)


precursor = cell.stock(cytosol, "importable_trmt11", U)
imported = cell.stock(matrix, "free_trmt11", U)
cofactor = cell.stock(matrix, "free_trmt112", U)
route = MatrixTrmtAssembly(catalytic=precursor, partner=free, imported=imported, cofactor=cofactor, complete=active)
parts: tuple[Component, ...] = (
    route, synthesis(precursor, 0 * U / T, source="Optional additional TRMT11 supply."),
    *(rule for stock, name in ((precursor, "trmt11_precursor"), (imported, "matrix_trmt11"),
                               (cofactor, "matrix_trmt112")) for rule in (
        Access(pool=stock).named(name + "_access"),
        degradation(stock, 0.1 / T, source="Borrow free TRMT112 lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, imported: 0 * U, cofactor: 0 * U}
