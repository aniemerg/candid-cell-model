"""P00441 RHEA:20696. Cytosolic SOD1, PMC9926313 equations
6 and 7. Follow Cu(II) to Cu(I) and back on zinc-containing
mature dimer sites. Keep matrix SOD2 physically separate.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_sod2 import Dismutation
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CopperDismutation(Dismutation):
    source = (
        "Buffer protons and retain both metals. Borrow SOD2 equal "
        "illustrative half-reaction rates at unit site input. "
        "No cross-compartment concentration equivalence assumed."
    )


rest = cell.stock(cytosol, "sod1_cu2_sites", U)
reduced = cell.stock(cytosol, "sod1_cu1_sites", U)
radical = cell.stock(cytosol, "superoxide", U)
route = CopperDismutation(oxidized_site=rest, reduced_site=reduced, radical=radical,
                           gas=oxygen, product=cytosolic)
# PMID 29449567 Data 2 row 4538 nondividing human hepatocytes.
# Borrow mean of 491.016 and 475.948 h for resting site turnover
# with local 10 min/T and short-lived reduced state protected.
loss = 0.693147 / (483.482 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=rest).named("sod1_rest_access"),
    Access(pool=radical).named("cytosol_superoxide_access"),
    synthesis(rest, loss * (1 * U), source="Balance unit mature sites."),
    degradation(rest, loss, source="Hepatocyte half-life proxy above."),
)
# Compare PRDX5 peroxide use at equal radical input with less SOD1.
# One completed cycle consumes two radicals and restores Cu(II).
start: dict[Stock, Quantity] = {rest: 1 * U, reduced: 0 * U, radical: 0 * U}
