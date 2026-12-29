"""P15692. Vary matrix retention at matched secretory input
and compare VEGFR2 occupancy with or without ESM1. Count one
VEGF-A165 dimer across free, matrix-bound and receptor-bound
states and one epitope across free, VEGF- and ESM1-bound sites.
Use the l10_esm1 accessible subset separate from integrin sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_esm1 import vegf, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixExchange(Component):
    source = (
        "PMID 14570917 stronger VEGF retention under acidic conditions "
        "and faster dissociation on recovery. Use 1/(U T) association "
        "matching VEGFR2 capture. Assume mean residence of 1 T at "
        "neutral and 4 T at the acidic end of an illustrative index. "
        "No pH calibration. Keep receptor access restricted to free "
        "ligand and retain ESM1 displacement of the same loaded sites."
    )
    ligand: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    acidic = parameter(0, within=(0, 1))
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * ligand * available,
                    per_cycle=[move(1, available, matrix), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * matrix / (1 + 3 * acidic),
                    per_cycle=[move(1, matrix, available), form(1, ligand)], publish_extent=True)


available = cell.stock(cytosol, "fn_vacant_vegfa165_sites", U)
parts: tuple[Component, ...] = (
    MatrixExchange(ligand=vegf, available=available, matrix=loaded),
    Access(pool=vegf).named("external_vegfa165_access"),
    Access(pool=loaded).named("fn_bound_vegfa165_access"),
)
start: dict[Stock, Quantity] = {available: 0 * U}
