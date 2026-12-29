"""PMID 16434404, in vitro ternary complex of beta ig-h3,
biglycan and collagen VI. Select intact glycan-bearing biglycan.
At matched collagen and gelatinase input vary extracellular TGFBI.
Compare free biglycan and MMP2 access. Count four of each collagen
VI chain and one biglycan in either binary or ternary complexes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bgn import ProteoglycanRetention, bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixTernary(ProteoglycanRetention):
    source = (
        "Assume reversible capture of one TGFBI per preformed binary "
        "unit. Borrow biglycan 1 T unit capture and 4 T residence. "
        "Only the binary can release collagen during this pulse. "
        "Omit covalent stabilization and higher-order aggregation."
    )


free = cell.stock(cytosol, "matrix_tgfbi", U)
assembled = cell.stock(cytosol, "matrix_tgfbi_biglycan_collagen_vi", U)
parts: tuple[Component, ...] = (
    MatrixTernary(core=free, partner=bound, bound=assembled),
    Access(pool=bound).named("biglycan_vi_contact_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, assembled: 0 * U}
