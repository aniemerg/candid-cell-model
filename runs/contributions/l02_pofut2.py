"""R-HSA-5173192, PMID 25544610. POFUT2 selects folded TSRs.

Follow one eligible unmodified repeat per input unit. Each modification
exchanges one ER GDP-fucose for GDP and supplies the B3GLCT acceptor.
The EMI and TSR routes share l02_fut10 donor allocation. Extension of
the TSR then competes with UGGT2 for UDP-glucose. No secretion inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_b3glct import acceptor
from runs.contributions.l06_pofut4 import gdp, lumen
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FoldedTsrTransfer(CoreM3Step):
    source = (
        "R-HSA-5173192. Borrow only the one-site stoichiometry and "
        "1/(U² T) dilute transfer coefficient, matching POFUT4. "
        "Use a GDP sugar and a folded repeat in place of core M3."
    )


active = cell.stock(cytosol, "er_active_pofut2", U)
bare = cell.stock(cytosol, "er_eligible_folded_tsr", U)
parts: tuple[Component, ...] = (
    FoldedTsrTransfer(active=active, site=bare, donor=lumen, product=acceptor, released=gdp),
    synthesis(active, 0.05 * U / T, source="Assume unit active supply as for POFUT4."),
    degradation(active, 0.05 / T, source="Borrow POFUT4 mean residence of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U}
