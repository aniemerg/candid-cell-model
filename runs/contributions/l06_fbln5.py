"""At fixed extracellular calcium and FBLN5 compare MFAP2 capture
and free elastin patches for LOXL1. This route binds tropoelastin
first. Each deposited patch still costs one FBLN5 and one LTBP4 site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ltbp4 import scaffold, fibulin, cargo, retained, site
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TropoelastinFirst(Component):
    source = (
        "R-HSA-1592387 PMID 18267938 divalent enhancement of "
        "fibulin-5:tropoelastin binding. Assume an alternative encounter "
        "order with permissive LTBP4 capture of the prebound pair, "
        "1 U Ca midpoint without depletion as in l12_fbln2 and "
        "l02_ltbp4 1/(U T) association, 0.5/T escape."
    )
    free: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * free * cargo * calcium / (1 * U + calcium),
                    per_cycle=[move(1, cargo, pair), spend(1, free)])
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, cargo), form(1, free)])
    deposit = cycle(rate=bind * pair * matrix,
                    per_cycle=[move(1, pair, patch), move(1, matrix, retained)], publish_extent=True)


pair = cell.stock(cytosol, "external_fbln5_tropoelastin", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("fbln5_tropoelastin_access"),
    Access(pool=fibulin).named("secreted_fbln5_access"),
    Access(pool=scaffold).named("matrix_ltbp4_access"),
    TropoelastinFirst(free=fibulin, calcium=bath, cargo=cargo, pair=pair,
                      matrix=scaffold, retained=retained, patch=site),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
